use super::*;

#[test]
fn binary_job_matches_text_header_and_rejects_invalid_results() -> Result<()> {
    let text = concat!(
        "##fileformat=VCFv4.2\n",
        "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
        "##contig=<ID=chrT,length=200>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n",
    );
    let lines = text.lines().map(str::to_owned).collect::<Vec<_>>();
    let file = tempfile::NamedTempFile::new()?;
    let mut writer = crate::bcf::BcfWriter::create(file.path(), false, 0, &lines)?;
    let mut site = SiteRecord {
        pos: 77,
        alleles: vec!["A".into(), "C".into()],
        qual: Some(40.),
        info: vec![],
        format: vec![(
            "GT",
            crate::bcf::SiteValue::Genotype(vec![Some(0), Some(1)]),
        )],
    };
    writer.write_site("chrT", &site)?;
    site.pos = 79;
    writer.write_site("chrT", &site)?;
    writer.finish()?;
    let bytes = std::fs::read(file.path())?;
    let mut body = bytes.as_slice();
    let (header, _, dict) = job_header::<true>(&mut body)?;
    assert_eq!(header, job_header::<true>(&mut text.as_bytes())?.0);
    let dict = dict.unwrap();
    let mut seen = Vec::new();
    records(
        &mut &body[..],
        &dict,
        Some(b"chrT"),
        Some((77, 79)),
        |_, r| {
            seen.push(r.pos);
            Ok(())
        },
    )?;
    assert_eq!(seen, [77, 79]);
    let check = |mut input: &[u8], name: &[u8], hi| {
        records(&mut input, &dict, Some(name), Some((77, hi)), |_, _| Ok(()))
    };
    assert!(check(body, b"chrT", 78).is_err());
    assert!(check(body, b"chrU", 79).is_err());
    assert!(check(&body[..body.len() - 1], b"chrT", 79).is_err());
    let reversed = [body, body].concat();
    assert!(check(&reversed, b"chrT", 79).is_err());
    let mut damaged = bytes.clone();
    let idx = damaged.windows(5).position(|w| w == b"IDX=0").unwrap();
    damaged[idx + 4] = b'1';
    assert!(job_header::<true>(&mut damaged.as_slice()).is_err());
    Ok(())
}
