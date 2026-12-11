//! gbtool: 1000 Genomes extraction, format measurements and benchmarks for genobits.

mod bench;
mod data;
mod encode;
mod measure;
mod pgcopy;
mod vcf;

use std::collections::HashSet;
use std::path::PathBuf;
use std::time::Instant;

fn usage() -> ! {
    eprintln!(
        "usage:
  gbtool encode <out_dir> <vcf.gz>...   each VCF, every record, as one site-major cohort file <out_dir>/<name>.gb
  gbtool pgcopy <file.gb|dir> <cohort_id> <name> <out_dir>   PostgreSQL COPY files for postgres/schema.sql (GB_TILE_SITES, default 65536)
  gbtool extract <out_dir> <sites.tsv|all> <vcf.gz>...   1000G VCFs -> samples.txt, sites.tsv, matrix.u8 (site-major bytes)
  gbtool bench <dir|synth:N:M> <label> [out_dir]   README benchmark (markdown) on extracted or synthetic data
  gbtool measure <dir> [people] [what=all|person|cohort|missing|dosage]   format measurements (markdown)"
    );
    std::process::exit(2)
}

fn threads() {
    let n = std::env::var("GB_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
    rayon::ThreadPoolBuilder::new().num_threads(n).build_global().ok();
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    threads();
    match args.first().map(String::as_str) {
        Some("extract") if args.len() >= 4 => extract(&args[1..]),
        Some("encode") if args.len() >= 3 => encode_all(&args[1..]),
        Some("pgcopy") if args.len() >= 5 => {
            let t = Instant::now();
            let c = pgcopy::load_source(std::path::Path::new(&args[1]));
            let ts: usize = std::env::var("GB_TILE_SITES").ok().and_then(|v| v.parse().ok()).unwrap_or(65536);
            pgcopy::write(&c, args[2].parse().unwrap(), &args[3], &args[1], std::path::Path::new(&args[4]), ts);
            eprintln!("{:.1}s", t.elapsed().as_secs_f64());
        }
        Some("bench") if args.len() >= 3 => {
            let t = Instant::now();
            let c = if let Some(spec) = args[1].strip_prefix("synth:") {
                let v: Vec<usize> = spec.split(':').map(|x| x.parse().unwrap()).collect();
                let s = genobits::synth::cohort(v[0], v[1], 2026);
                data::Cohort { names: s.samples.iter().map(|x| x.name.clone()).collect(), sites: s.sites, bytes: s.cells }
            } else {
                data::load(std::path::Path::new(&args[1]), None)
            };
            eprintln!("loaded {} x {} in {:.1}s", c.n(), c.m(), t.elapsed().as_secs_f64());
            bench::run(&c, &args[2], args.get(3).map(std::path::Path::new));
        }
        Some("measure") if args.len() >= 2 => {
            let t = Instant::now();
            let c = data::load(std::path::Path::new(&args[1]), None);
            eprintln!("loaded {} x {} in {:.1}s", c.n(), c.m(), t.elapsed().as_secs_f64());
            let k: usize = args.get(2).and_then(|v| v.parse().ok()).unwrap_or(100);
            let what = args.get(3).map(String::as_str).unwrap_or("all");
            if matches!(what, "all" | "person") { measure::per_person(&c, k); }
            if matches!(what, "all" | "missing") { measure::missing(&c, k.min(50)); }
            if matches!(what, "all" | "dosage") { measure::dosage_r2(&c, 20000); }
            if matches!(what, "all" | "cohort") { measure::cohort_layouts(&c); }
        }
        _ => usage(),
    }
}

/// `sites` is a TSV whose 2nd/3rd columns are chrom and pos (opensourcegenome's site export), or `all`.
fn extract(args: &[String]) {
    let out = PathBuf::from(&args[0]);
    let keep: Option<HashSet<(String, u32)>> = (args[1] != "all").then(|| {
        std::fs::read_to_string(&args[1])
            .unwrap()
            .lines()
            .filter_map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                Some((f.get(1)?.to_string(), f.get(2)?.parse().ok()?))
            })
            .collect()
    });
    let mut first = true;
    let mut total = 0;
    for vcf in &args[2..] {
        let t = Instant::now();
        let (names, rows) = vcf::scan(std::path::Path::new(vcf), keep.as_ref());
        let rows = vcf::dedup(rows);
        total += rows.len();
        vcf::write_out(&out, &names, &rows, !first);
        first = false;
        eprintln!("{vcf}: {} sites kept, {} samples, {:.1}s (total {total})", rows.len(), names.len(), t.elapsed().as_secs_f64());
    }
}

fn encode_all(args: &[String]) {
    let out = PathBuf::from(&args[0]);
    std::fs::create_dir_all(&out).unwrap();
    let ts: usize = std::env::var("GB_TILE_SITES").ok().and_then(|v| v.parse().ok()).unwrap_or(4096);
    let level: i32 = std::env::var("GB_LEVEL").ok().and_then(|v| v.parse().ok()).unwrap_or(3);
    println!("| file | sites | people | genobits bytes | VCF.gz bytes | ratio | bytes/person | multi-allelic records | seconds |");
    println!("|---|---:|---:|---:|---:|---:|---:|---:|---:|");
    for vcf in &args[1..] {
        let p = std::path::Path::new(vcf);
        let name = p.file_name().unwrap().to_string_lossy().split('.').find(|s| s.starts_with("chr")).unwrap_or("out").to_string();
        let dest = out.join(format!("{name}.gb"));
        let s = encode::encode_vcf(p, &dest, ts, level);
        let vcf_bytes = std::fs::metadata(p).unwrap().len();
        println!(
            "| {name}.gb | {} | {} | {} | {} | {:.1}x | {} | {} | {:.0} |",
            s.sites, s.samples, s.bytes, vcf_bytes, vcf_bytes as f64 / s.bytes as f64, s.bytes / s.samples.max(1), s.multi_allelic, s.seconds
        );
        if s.same_code > 0 {
            eprintln!("{name}: {} records whose first alternate codes the same as the reference (MNPs etc.)", s.same_code);
        }
    }
}
