use anyhow::Result;
use clap::{Parser, Subcommand};
use std::time::Instant;

use kira_bio_tools::cli::args::*;
use kira_bio_tools::cli::commands::*;

#[derive(Parser)]
#[command(name = "kira-bt")]
#[command(about = "High-performance bioinformatics tools with full tabix compatibility")]
#[command(version, author)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

// One variant per command carries its clap args; the boxes such a size
// difference would buy are not worth the indirection on a one-shot parse.
#[allow(clippy::large_enum_variant)]
#[derive(Subcommand)]
enum Commands {
    #[command(about = "Build annotation index (.ani) from VCF")]
    AnnotateIndex(AnnotateIndexArgs),

    #[command(about = "Annotate VCF using ANI index (bcftools annotate -a style)")]
    Annotate(AnnotateArgs),

    #[command(about = "Annotate server (stdin commands)")]
    AnnotateServe(AnnotateServeArgs),

    #[command(about = "Tabix-compatible indexer and query tool")]
    Tabix(TabixArgs),

    #[command(about = "Index VCF/BCF files", visible_alias = "idx")]
    Index(IndexArgs),

    #[command(
        about = "Index a VCF file (extended functionality)",
        visible_alias = "kindex"
    )]
    RegionIndex(RegionIndexArgs),

    #[command(about = "Transform VCF/BCF into user-defined formats")]
    Query(QueryCompatArgs),

    #[command(
        about = "Query regions from indexed VCF (extended functionality)",
        visible_alias = "rquery"
    )]
    RegionQuery(RegionQueryArgs),

    #[command(about = "Display index statistics")]
    Stat(StatArgs),

    #[command(about = "List chromosome names from index")]
    List(ListArgs),

    #[command(about = "Print VCF header", visible_alias = "H")]
    Header(HeaderArgs),

    #[command(about = "View VCF/BCF file headers")]
    Head(HeadArgs),

    #[command(about = "Normalization", visible_alias = "N")]
    Norm(NormArgs),

    #[command(about = "Build ANI annotation index")]
    DbBuild(DbBuildArgs),

    #[command(about = "Filter")]
    Filter(FilterArgs),

    #[command(about = "Check sample concordance, detect sample swaps and contamination")]
    Gtcheck(GtcheckArgs),

    #[command(about = "Export VCF/BCF to a VCF Zarr store (sgkit / vcf2zarr layout)")]
    Zarr(ZarrArgs),

    #[command(about = "Haplotype aware consequence caller")]
    Csq(CsqArgs),

    #[command(about = "Convert VCF/BCF to other formats and back")]
    Convert(ConvertArgs),

    #[command(about = "Create consensus sequence by applying VCF variants")]
    Consensus(ConsensusArgs),

    #[command(about = "Concatenate VCF/BCF files from the same set of samples")]
    Concat(ConcatArgs),

    #[command(about = "Copy Number Variation caller")]
    Cnv(CnvArgs),

    #[command(about = "SNP/indel calling")]
    Call(CallArgs),

    #[command(about = "Multi-way pileup producing genotype likelihoods")]
    Mpileup(MpileupArgs),

    #[command(about = "Sort VCF/BCF files")]
    Sort(SortArgs),

    #[command(about = "Produce VCF/BCF stats (former vcfcheck)")]
    Stats(StatsArgs),

    #[command(about = "Identify runs of homo/auto-zygosity")]
    Roh(RohArgs),

    #[command(about = "Modify VCF/BCF header, change sample names")]
    Reheader(ReheaderArgs),

    #[command(about = "Detect contaminations and whole-chromosome aberrations")]
    Polysomy(PolysomyArgs),

    #[command(about = "Merge VCF/BCF files from non-overlapping sample sets")]
    Merge(MergeArgs),

    #[command(about = "Intersections of VCF/BCF files")]
    Isec(IsecArgs),

    #[command(about = "Build / manage .ktile sidecars for fast re-annotation")]
    Tile(TileArgs),

    #[command(about = "VCF/BCF conversion, view, subset and filter")]
    View(ViewArgs),

    #[command(about = "BAM viewer/filter (samtools view -b analog)")]
    Samview(SamViewArgs),

    #[command(about = "Fused align -> sort/markdup -> mpileup in one process (only VCF on disk)")]
    Solid(SolidArgs),

    #[command(about = "Run or collect exported solid contig jobs")]
    SolidJobs(SolidJobsArgs),
}

/// Subcommands that parse the tokens after `--` themselves (bcftools-style
/// option passthrough). Everywhere else a bare `--` is dropped so bcftools
/// command lines written as `kira-bt cmd ... -- <bcftools options>` still work.
const PASSTHROUGH_COMMANDS: &[&str] = &[
    "convert", "idx", "index", "polysomy", "reheader", "roh", "sort",
];

fn main() -> Result<()> {
    let mut argv: Vec<std::ffi::OsString> = std::env::args_os().collect();
    let sub = argv.get(1).and_then(|s| s.to_str()).map(str::to_string);
    if let Some(sub) = sub
        && !PASSTHROUGH_COMMANDS.contains(&sub.as_str())
    {
        argv.retain(|a| a != "--");
    }
    // One thread budget for every pool in the process (BGZF, rayon, BAM decoding).
    let argv_utf8: Vec<String> = argv
        .iter()
        .filter_map(|a| a.to_str().map(str::to_string))
        .collect();
    if let Some(n) = kira_bio_tools::threads::budget_from_argv(&argv_utf8) {
        kira_bio_tools::threads::set_budget(n);
        kira_bio_tools::threads::init_rayon();
    }
    let cli = Cli::parse_from(argv);
    let start = Instant::now();

    let result = match cli.command {
        Commands::Tabix(args) => cmd_tabix(args),
        Commands::Index(args) => cmd_index(args),
        Commands::RegionIndex(args) => cmd_region_index(args),
        Commands::Query(args) => cmd_query(args),
        Commands::RegionQuery(args) => cmd_region_query(args),
        Commands::Stat(args) => cmd_stat(args),
        Commands::List(args) => cmd_list(args),
        Commands::Header(args) => cmd_header(args),
        Commands::Head(args) => cmd_head(args),
        Commands::Norm(args) => cmd_norm(args),
        Commands::AnnotateIndex(args) => cmd_annotate_index(args),
        Commands::Annotate(args) => cmd_annotate(args),
        Commands::AnnotateServe(args) => cmd_annotate_serve(args),
        Commands::DbBuild(args) => cmd_db_build(args),
        Commands::Filter(args) => cmd_filter(&args),
        Commands::Gtcheck(args) => cmd_gtcheck(args),
        Commands::Zarr(args) => cmd_zarr(args),
        Commands::Csq(args) => cmd_csq(args),
        Commands::Convert(args) => cmd_convert(args),
        Commands::Consensus(args) => cmd_consensus(args),
        Commands::Concat(args) => cmd_concat(args),
        Commands::Cnv(args) => cmd_cnv(args),
        Commands::Call(args) => cmd_call(args),
        Commands::Mpileup(args) => cmd_mpileup(args),
        Commands::Sort(args) => cmd_sort(args),
        Commands::Stats(args) => cmd_stats(args),
        Commands::Roh(args) => cmd_roh(args),
        Commands::Reheader(args) => cmd_reheader(args),
        Commands::Polysomy(args) => cmd_polysomy(args),
        Commands::Merge(args) => cmd_merge(args),
        Commands::Isec(args) => cmd_isec(args),
        Commands::Tile(args) => cmd_tile(args),
        Commands::View(args) => cmd_view(args),
        Commands::Samview(args) => cmd_samview(args),
        Commands::Solid(args) => cmd_solid(args),
        Commands::SolidJobs(args) => cmd_solid_jobs(args),
    };

    if std::env::var("KIRA_BT_TIMING").is_ok() {
        let elapsed = start.elapsed();
        eprintln!("Total time: {:.3}s", elapsed.as_secs_f64());
    }

    result
}
