use super::*;

#[test]
fn numeric_precision_matches_the_original_decimal_fields() {
    for value in [
        2394.0 / 40.0,
        59.75,
        59.25,
        0.15,
        0.125,
        1.005,
        49.995,
        255.,
    ] {
        assert_eq!(
            round_fixed(value, 10.),
            format!("{value:.1}").parse::<f32>().unwrap()
        );
        assert_eq!(
            round_fixed(value, 100.),
            format!("{value:.2}").parse::<f32>().unwrap()
        );
    }
}

#[test]
fn preselected_indel_distinguishes_pileup_depth_from_scored_depth() -> Result<()> {
    let evidence = SiteEvidence {
        depth: 10,
        site_depth: 12,
        mean_mq: 58.0,
        counts: &[4, 6],
        forward: &[1, 4],
        quals: &[120, 180],
        clips: 0,
    };
    let tags = super::super::AnnotateSpec::parse(Some("FORMAT/DP,FORMAT/AD"))?;
    let site = evidence.record(
        &tags,
        None,
        42,
        &["AC", "A"],
        &[0, 1],
        true,
        Some(40.),
        genotype(Some((0, 1)), 2, &[0, 1]),
    )?;
    assert!(matches!(site.info[0], ("DP", SiteValue::Int(12))));
    assert!(matches!(site.format[1], ("DP", SiteValue::Int(10))));
    assert!(matches!(&site.format[2], ("AD", SiteValue::Ints(ad)) if ad == &[4,6]));
    Ok(())
}
