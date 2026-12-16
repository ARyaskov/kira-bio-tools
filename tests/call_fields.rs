#![cfg(feature = "cli")]

use std::collections::HashMap;
use std::path::Path;
use std::process::{Command, Output};

const HEADER: &str = concat!(
    "##fileformat=VCFv4.3\n",
    "##contig=<ID=chr1,length=1000>\n",
    "##INFO=<ID=QS,Number=R,Type=Float,Description=\"Quality sum\">\n",
    "##INFO=<ID=XA,Number=A,Type=Integer,Description=\"Per alternate allele\">\n",
    "##INFO=<ID=XR,Number=R,Type=Integer,Description=\"Per allele\">\n",
    "##INFO=<ID=XG,Number=G,Type=Integer,Description=\"Per genotype\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
    "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">\n",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depth\">\n",
    "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n",
    "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Genotype posterior\">\n",
    "##FORMAT=<ID=XA,Number=A,Type=Integer,Description=\"Per alternate allele\">\n",
    "##FORMAT=<ID=XG,Number=G,Type=Integer,Description=\"Per genotype\">\n",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n",
);

const SITE: &str = concat!(
    "chr1\t11\t.\tA\tC,G,<*>\t.\t.\t",
    "QS=0.05,0,0.95,0;XA=11,22,33;XR=10,11,22,33;XG=0,1,2,3,4,5,6,7,8,9\t",
    "GT:AD:GP:PL:GQ:XA:XG\t",
    "0/0:1,0,18,0:1,0,0,0,0,0,0,0,0,0:120,150,170,30,100,0,140,160,100,170:5:11,22,33:0,1,2,3,4,5,6,7,8,9\n",
);

fn kira() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-bt"))
}

fn run_call(work: &Path, record: &str, args: &[&str]) -> Output {
    let path = work.join("input.vcf");
    std::fs::write(&path, format!("{HEADER}{record}")).unwrap();
    kira().arg("call").args(args).arg(path).output().unwrap()
}

fn text(output: Output) -> String {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn row(output: &str) -> Vec<&str> {
    output
        .lines()
        .find(|line| !line.starts_with('#'))
        .unwrap()
        .split('\t')
        .collect()
}

fn sample<'a>(row: &[&'a str]) -> HashMap<&'a str, &'a str> {
    row[8].split(':').zip(row[9].split(':')).collect()
}

fn assert_posterior(values: &str, genotypes: usize, chosen: usize) {
    let gp: Vec<f64> = values
        .split(',')
        .map(|x| x.parse::<f64>().unwrap())
        .collect();
    assert_eq!(gp.len(), genotypes);
    assert!((gp.iter().sum::<f64>() - 1.0).abs() < 1e-5);
    assert!(gp[chosen] > 0.99, "{gp:?}");
}

#[test]
fn call_replaces_stale_confidence_and_trims_allele_and_genotype_fields() {
    let dir = tempfile::tempdir().unwrap();
    for (ploidy, gt, pl, xg, posterior_size) in [
        ("1", "1", "120,0", "0,5", 2),
        ("2", "1/1", "120,30,0", "0,3,5", 3),
    ] {
        let called = text(run_call(
            dir.path(),
            SITE,
            &["-m", "-a", "GQ,GP", "--ploidy", ploidy],
        ));
        let row = row(&called);
        let sample = sample(&row);
        assert_eq!(row[4], "G");
        assert_eq!(
            row[7],
            format!("XA=22;XR=10,22;XG=0,3,5;AC={ploidy};AN={ploidy}")
        );
        assert_eq!(sample["GT"], gt);
        assert_eq!(sample["PL"], pl);
        assert_eq!(sample["GQ"], "127");
        assert_eq!(sample["AD"], "1,18");
        assert_eq!(sample["XA"], "22");
        assert_eq!(sample["XG"], xg);
        assert_posterior(sample["GP"], posterior_size, posterior_size - 1);
    }

    let called = text(run_call(dir.path(), SITE, &["-m"]));
    let fields = sample(&row(&called));
    assert!(!fields.contains_key("GQ"));
    assert!(!fields.contains_key("GP"));
    for key in ["GQ", "GP"] {
        assert!(!called.contains(&format!("##FORMAT=<ID={key},")));
    }
}

fn records(text: &str) -> Vec<&str> {
    text.lines().filter(|line| !line.starts_with('#')).collect()
}

fn check_population_counts(fixture: &str, options: &[&str]) {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/call")
        .join(fixture);
    let expected = std::fs::read_to_string(dir.join("out.bcf.ref.vcf")).unwrap();
    let actual = text(
        kira()
            .current_dir(dir)
            .args(["call", "-mv"])
            .args(options)
            .arg("in.vcf")
            .output()
            .unwrap(),
    );
    assert_eq!(row(&actual)[7], row(&expected)[7]);
    assert_eq!(records(&actual), records(&expected));
}

#[test]
fn call_preserves_population_counts_when_trimming_a_real_alt() {
    check_population_counts("test15", &[]);
}

#[test]
fn call_preserves_population_priors_when_trimming_the_unseen_alt() {
    check_population_counts("test17", &["-F", "AN_POP,AC_POP"]);
}

#[test]
fn call_keeps_custom_panel_counts_but_remaps_other_allele_fields() {
    let dir = tempfile::tempdir().unwrap();
    let input = HEADER.replace(
        "##INFO=<ID=QS",
        concat!(
            "##INFO=<ID=N_PANEL,Number=1,Type=Integer,Description=\"Panel size\">\n",
            "##INFO=<ID=K_PANEL,Number=A,Type=Integer,Description=\"Panel counts\">\n",
            "##INFO=<ID=QS"
        ),
    );
    let site = SITE.replace("QS=", "N_PANEL=100;K_PANEL=1,80,3;QS=");
    let path = dir.path().join("input.vcf");
    std::fs::write(&path, format!("{input}{site}")).unwrap();
    let called = text(
        kira()
            .args(["call", "-mv", "-F", "N_PANEL,K_PANEL"])
            .arg(path)
            .output()
            .unwrap(),
    );
    let fields = row(&called);
    assert_eq!(fields[4], "G");
    assert_eq!(
        fields[7],
        "N_PANEL=100;K_PANEL=1,80,3;XA=22;XR=10,22;XG=0,3,5;AC=2;AN=2"
    );
    assert_eq!(sample(&fields)["XA"], "22");
}

#[test]
fn reference_call_preserves_panel_counts_without_emitting_called_ac() {
    let dir = tempfile::tempdir().unwrap();
    let input = HEADER.replace("##INFO=<ID=XA,", "##INFO=<ID=AC_POP,");
    let site = SITE.replace("XA=11,22,33", "AC_POP=1,80,3").replace(
        "120,150,170,30,100,0,140,160,100,170",
        "0,100,200,100,200,200,120,210,220,230",
    );
    let path = dir.path().join("ref.vcf");
    std::fs::write(&path, format!("{input}{site}")).unwrap();
    let called = text(kira().args(["call", "-m"]).arg(path).output().unwrap());
    let fields = row(&called);
    assert_eq!(fields[4], ".");
    assert_eq!(fields[7], "AC_POP=1,80,3;XR=10;XG=0;AN=2");
}

#[test]
fn consensus_trims_allele_fields_and_recomputes_requested_gq() {
    let dir = tempfile::tempdir().unwrap();
    let site = SITE.replace(
        "120,150,170,30,100,0,140,160,100,170",
        "120,30,0,140,150,170,160,170,180,190",
    );
    let called = text(run_call(dir.path(), &site, &["-c", "-a", "GQ"]));
    let row = row(&called);
    assert_eq!(row[4], "C");
    assert!(row[7].starts_with("XA=11;XR=10,11;XG=0,1,2;"));
    let sample = sample(&row);
    assert_eq!(sample["GT"], "1/1");
    assert_eq!(sample["PL"], "120,30,0");
    assert_eq!(sample["GQ"], "57");
    assert_eq!(sample["XA"], "11");
    assert_eq!(sample["XG"], "0,1,2");
    assert!(!sample.contains_key("GP"));
}

#[test]
fn call_reports_absent_and_invalid_likelihoods() {
    let dir = tempfile::tempdir().unwrap();
    for (fmt, sample, message) in [
        ("AD:DP", "1,18:19", "requires FORMAT/PL at chr1:11"),
        ("PL", "120,0", "invalid PL cardinality at chr1:11"),
        ("PL", "120,bad,0", "invalid PL value"),
    ] {
        let record = format!("chr1\t11\t.\tA\tG\t.\t.\t.\t{fmt}\t{sample}\n");
        let result = run_call(dir.path(), &record, &["-m"]);
        assert!(!result.status.success());
        assert!(
            String::from_utf8_lossy(&result.stderr).contains(message),
            "{result:?}"
        );
    }
}

#[test]
fn solid_hides_pl_only_after_haploid_calling() {
    let dir = tempfile::tempdir().unwrap();
    let mut seed = 0x77ef7cu64;
    let reference: Vec<_> = (0..2500)
        .map(|_| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[((seed >> 60) & 3) as usize]
        })
        .collect();
    let alternate = if reference[1000] == b'A' { b'T' } else { b'A' };
    std::fs::write(
        dir.path().join("ref.fa"),
        format!(">chr1\n{}\n", std::str::from_utf8(&reference).unwrap()),
    )
    .unwrap();
    let mut reads = String::new();
    for start in 940..958 {
        let mut seq = reference[start..start + 150].to_vec();
        seq[1000 - start] = alternate;
        reads.push_str(&format!(
            "@r{start}\n{}\n+\n{}\n",
            std::str::from_utf8(&seq).unwrap(),
            "I".repeat(150)
        ));
    }
    std::fs::write(dir.path().join("reads.fq"), reads).unwrap();

    for legacy in [false, true] {
        let run = |annotations| {
            let mut cmd = kira();
            cmd.current_dir(dir.path()).args([
                "solid",
                "--aligner-ref",
                "ref.fa",
                "--aligner-r1",
                "reads.fq",
                "--call",
                "--call-ploidy",
                "1",
                "--call-annotate",
                "GQ,GP",
                "--mpileup-annotate",
                annotations,
                "-t",
                "2",
                "-o",
                "out.vcf",
            ]);
            if legacy {
                cmd.arg("--legacy-call");
            }
            let _ = text(cmd.output().unwrap());
            std::fs::read_to_string(dir.path().join("out.vcf")).unwrap()
        };

        let regular = run("AD,DP,GQ");
        let hidden = run("AD,DP,GQ,-PL");
        let regular_row = row(&regular);
        let hidden_row = row(&hidden);
        assert_eq!(&regular_row[..8], &hidden_row[..8]);
        assert_eq!(regular_row[1], "1001");
        let regular_sample = sample(&regular_row);
        let hidden_sample = sample(&hidden_row);
        assert_eq!(regular_sample["GT"], "1");
        assert_posterior(regular_sample["GP"], 2, 1);
        assert!(regular_sample["GQ"].parse::<u32>().unwrap() > 40);
        assert_eq!(regular_sample["PL"].split(',').count(), 2);
        assert!(!hidden.contains("##FORMAT=<ID=PL,"));
        assert!(!hidden_sample.contains_key("PL"));
        for key in ["GT", "GQ", "GP", "DP", "AD"] {
            assert_eq!(regular_sample[key], hidden_sample[key]);
        }
    }
}

#[test]
#[ignore = "requires bcftools"]
fn diploid_recalling_matches_bcftools_for_standard_genotype_fields() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("input.vcf");
    let bcftools = std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into());
    let args = ["-m", "-a", "GQ,GP"];
    let actual = text(run_call(dir.path(), SITE, &args));
    let reference = text(
        Command::new(bcftools)
            .arg("call")
            .args(args)
            .arg(path)
            .output()
            .unwrap(),
    );
    let actual_row = row(&actual);
    let reference_row = row(&reference);
    assert_eq!(&actual_row[..7], &reference_row[..7]);
    let ours = sample(&actual_row);
    let oracle = sample(&reference_row);
    for key in ["GT", "PL", "AD", "GQ"] {
        assert_eq!(ours[key], oracle[key]);
    }
    for (a, b) in ours["GP"].split(',').zip(oracle["GP"].split(',')) {
        assert!((a.parse::<f64>().unwrap() - b.parse::<f64>().unwrap()).abs() < 1e-6);
    }
}

#[test]
fn trio_gq_matches_the_probability_of_the_jointly_called_genotype() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("trio.vcf");
    let input = HEADER.replace(
        "FORMAT\ts1\n",
        "FORMAT\tfather\tmother\tchild\tanchor_ref\tanchor_alt\n",
    );
    std::fs::write(&path, format!("{input}chr1\t11\t.\tA\tG\t.\t.\tQS=0.5,0.5\tPL\t0,0,1\t0,0,7\t1,12,0\t0,40,80\t80,40,0\n")).unwrap();
    let ped = dir.path().join("trio.ped");
    std::fs::write(
        &ped,
        concat!(
            "fam father 0 0 1 0\n",
            "fam mother 0 0 2 0\n",
            "fam child father mother 1 0\n",
            "fam anchor_ref 0 0 1 0\n",
            "fam anchor_alt 0 0 1 0\n",
        ),
    )
    .unwrap();
    let called = text(
        kira()
            .args(["call", "-m", "-a", "GQ,GP", "-P", "0", "-C", "trio", "-S"])
            .arg(ped)
            .arg(path)
            .output()
            .unwrap(),
    );
    let row = row(&called);
    let child: HashMap<_, _> = row[8].split(':').zip(row[11].split(':')).collect();
    assert_eq!(child["GT"], "1/1");
    let gp = child["GP"]
        .split(',')
        .map(|x| x.parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    assert!((gp[2] - 0.353698).abs() < 1e-6);
    assert!(gp[0] > gp[2]);
    assert_eq!(child["GQ"], "1");
}

#[test]
#[ignore = "requires bcftools"]
fn zero_ploidy_likelihoods_do_not_change_site_quality() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/call/test3");
    let bcftools = std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into());
    let params = [
        "call",
        "-m",
        "--ploidy-file",
        "call-ploidy.1.txt",
        "-S",
        "call-ploidy.1.ped",
        "in.vcf",
    ];
    let expected = text(
        Command::new(bcftools)
            .current_dir(&dir)
            .args(params)
            .output()
            .unwrap(),
    );
    let actual = text(kira().current_dir(&dir).args(params).output().unwrap());
    assert_eq!(records(&expected).len(), 3);
    assert_eq!(records(&actual), records(&expected));
    assert_eq!(row(&actual)[9], ".");
}
