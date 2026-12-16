use super::*;
use crate::bcf::reader::BcfReader;

#[test]
fn write_then_read_back() {
    let h = vec![
        "##fileformat=VCFv4.2".to_string(),
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">".to_string(),
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">".to_string(),
        "##contig=<ID=1>".to_string(),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1".to_string(),
    ];
    let mut tmp = std::env::temp_dir();
    tmp.push(format!("kira_bt_bcf_test_{}.bcf", std::process::id()));
    let _ = std::fs::remove_file(&tmp);
    {
        let mut w = BcfWriter::create(&tmp, false, 0, &h).unwrap();
        w.write_vcf_line("1\t100\t.\tA\tT\t60\tPASS\tDP=42\tGT\t0/1")
            .unwrap();
        w.write_vcf_line("1\t200\trs1\tC\tG\t.\t.\t.\tGT\t1|1")
            .unwrap();
        w.finish().unwrap();
    }
    let mut r = BcfReader::open(&tmp).unwrap();
    let l1 = r.read_record_line().unwrap().unwrap();
    let l2 = r.read_record_line().unwrap().unwrap();
    let l3 = r.read_record_line().unwrap();
    assert!(l1.starts_with("1\t100\t."));
    assert!(l1.contains("DP=42"));
    assert!(l2.contains("rs1"));
    assert!(l3.is_none());
    let _ = std::fs::remove_file(&tmp);
}

const SITE_HEADER: &str = concat!(
    "##fileformat=VCFv4.3\n",
    "##contig=<ID=chrA>\n",
    "##contig=<ID=chrB>\n",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
    "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Mapping quality\">\n",
    "##INFO=<ID=INDEL,Number=0,Type=Flag,Description=\"Indel\">\n",
    "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Probabilities\">\n",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Depths\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\n",
);

#[test]
fn direct_sites_preserve_float_bits_and_reference_block_spans() -> Result<()> {
    use crate::bcf::SiteValue::*;
    use crate::bcf::record::{record_end0, record_meta};
    use crate::bcf::typed::FLOAT_MISSING_BITS;
    use crate::vcf::sink::{OutputKind, StreamingVcfSink};

    let precise = f32::from_bits(0x4270_0001);
    let gp = f32::from_bits(0x3e80_0001);
    let variant = SiteRecord {
        pos: 31,
        alleles: vec!["AA".into(), "A".into(), "AAT".into()],
        qual: Some(precise),
        info: vec![("INDEL", Flag), ("MQ", Float(precise))],
        format: vec![
            ("GT", Genotype(vec![Some(2), None])),
            ("AD", Ints(vec![7, 200, 70001])),
            ("GP", Floats(vec![gp, 0.0, 0.25, 0.25, 0.25, 0.0])),
        ],
    };
    let block = SiteRecord {
        pos: 35,
        alleles: vec!["C".into(), "<NON_REF>".into()],
        qual: None,
        info: vec![("END", Int(101))],
        format: vec![
            ("GT", Genotype(vec![Some(0)])),
            ("AD", Missing),
            ("GP", Missing),
        ],
    };
    let dir = tempfile::tempdir()?;
    for level in [0, 6] {
        let path = dir.path().join(format!("site-{level}.bcf"));
        let mut sink = StreamingVcfSink::new(Some(&path), OutputKind::Bcf(level));
        assert!(sink.is_bcf());
        assert!(sink.write_site("chrB", &variant).is_err());
        for part in SITE_HEADER.as_bytes().chunks(7) {
            sink.write_all(part)?;
        }
        assert!(sink.write_rendered_site(b"chrB\t31\n").is_err());
        sink.write_site("chrB", &variant)?;
        sink.write_site("chrB", &block)?;
        sink.finish()?;
        let mut reader = BcfReader::open(&path)?;
        let (shared, indiv) = reader.read_record_raw()?.unwrap();
        let meta = record_meta(&shared).unwrap();
        assert_eq!((meta.rid, meta.pos, meta.rlen), (1, 30, 2));
        assert_eq!(&shared[12..16], &precise.to_le_bytes());
        assert!(shared.ends_with(&precise.to_le_bytes()));
        assert!(indiv[indiv.len() - 24..].starts_with(&gp.to_le_bytes()));
        let (rid, site) = SiteRecord::decode_solid(&shared, &indiv, &reader.dict)?;
        assert_eq!((rid, site.pos, site.qual), (1, 31, Some(precise)));
        assert!(matches!(&site.info[1].1, Float(n) if *n==precise));
        assert!(matches!(&site.format[0].1, Genotype(g) if *g==[Some(2),None]));
        assert!(matches!(&site.format[1].1, Ints(v) if *v==[7,200,70001]));
        assert!(matches!(&site.format[2].1, Floats(v) if v[0]==gp));
        assert!(
            reader
                .decode(&shared, &indiv)?
                .contains("\tGT:AD:GP\t2/.:7,200,70001:")
        );
        let (shared, indiv) = reader.read_record_raw()?.unwrap();
        assert_eq!(record_end0(&record_meta(&shared).unwrap()), 101);
        assert_eq!(&shared[12..16], &FLOAT_MISSING_BITS.to_le_bytes());
        let (_, block) = SiteRecord::decode_solid(&shared, &indiv, &reader.dict)?;
        assert!(block.qual.is_none());
        assert!(matches!(block.info.as_slice(), [("END", Int(101))]));
        assert!(
            matches!(block.format.as_slice(),[("GT",Genotype(gt)),("AD",Missing),("GP",Missing)] if gt.as_slice()==[Some(0)])
        );
        assert_eq!(
            reader.decode(&shared, &indiv)?,
            "chrB\t35\t.\tC\t<NON_REF>\t.\t.\tEND=101\tGT:AD:GP\t0:.:."
        );
        assert!(reader.read_record_raw()?.is_none());
    }
    Ok(())
}

#[test]
fn direct_site_errors_leave_no_partial_record() -> Result<()> {
    use crate::bcf::SiteValue::*;
    use crate::vcf::sink::{OutputKind, StreamingVcfSink};
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("site.bcf");
    let mut sink = StreamingVcfSink::new(Some(&path), OutputKind::Bcf(0));
    sink.write_all(SITE_HEADER.as_bytes())?;
    let mut site = SiteRecord {
        pos: 0,
        alleles: vec!["G".into()],
        qual: None,
        info: vec![],
        format: vec![("GT", Genotype(vec![Some(0)]))],
    };
    assert!(sink.write_site("chrA", &site).is_err());
    site.pos = i32::MAX as u32 + 1;
    assert!(sink.write_site("chrA", &site).is_err());
    site.pos = 7;
    assert!(sink.write_site("absent", &site).is_err());
    site.info.push(("END", Int(2)));
    assert!(sink.write_site("chrA", &site).is_err());
    site.info.clear();
    site.format[0].1 = Genotype(vec![Some(1)]);
    assert!(sink.write_site("chrA", &site).is_err());
    site.format[0].1 = Missing;
    sink.write_site("chrA", &site)?;
    site.pos = 8;
    site.format[0].1 = PhasedHomRef;
    sink.write_site("chrA", &site)?;
    sink.finish()?;
    let mut reader = BcfReader::open(&path)?;
    assert_eq!(
        reader.read_record_line()?.as_deref(),
        Some("chrA\t7\t.\tG\t.\t.\t.\t.\tGT\t.")
    );
    assert_eq!(
        reader.read_record_line()?.as_deref(),
        Some("chrA\t8\t.\tG\t.\t.\t.\t.\tGT\t0|0")
    );
    assert!(reader.read_record_raw()?.is_none());
    Ok(())
}

#[test]
fn rendered_sites_require_complete_text_records() -> Result<()> {
    use crate::vcf::sink::{OutputKind, StreamingVcfSink};
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("site.vcf");
    let mut sink = StreamingVcfSink::new(Some(&path), OutputKind::Vcf);
    let record = b"chrA\t7\t.\tG\t.\t.\t.\tMQ=61.12500001\tGT\t0\n";
    assert!(sink.write_rendered_site(record).is_err());
    sink.write_all(SITE_HEADER.as_bytes())?;
    assert!(
        sink.write_rendered_site(&record[..record.len() - 1])
            .is_err()
    );
    sink.write_rendered_site(record)?;
    sink.write_all(b"chrA\t8")?;
    assert!(sink.write_rendered_site(record).is_err());
    sink.write_all(b"\t.\tG\t.\t.\t.\t.\tGT\t0\n")?;
    sink.finish()?;
    assert!(
        std::fs::read(path)?
            .windows(record.len())
            .any(|line| line == record)
    );
    Ok(())
}

#[test]
fn solid_bcf_decoder_rejects_bad_lengths_types_and_genotypes() -> Result<()> {
    use crate::bcf::SiteValue::*;
    use crate::bcf::typed::{BT_INT8, INT32_MISSING};
    let headers = SITE_HEADER.lines().map(String::from).collect::<Vec<_>>();
    let dict = parse_header_to_dict(&headers);
    let site = SiteRecord {
        pos: 7,
        alleles: vec!["A".into(), "C".repeat(18)],
        qual: None,
        info: vec![],
        format: vec![
            ("GT", Genotype(vec![None, Some(1)])),
            ("AD", Ints(vec![INT32_MISSING, 4])),
        ],
    };
    let mut buf = Vec::new();
    site.encode("chrB", &dict, &mut buf)?;
    let (shared, indiv) = crate::bcf::record::read_record_raw(&mut &buf[..])?.unwrap();
    let (_, decoded) = SiteRecord::decode_solid(&shared, &indiv, &dict)?;
    assert_eq!(decoded.alleles, site.alleles);
    assert!(matches!(&decoded.format[1].1,Ints(v) if *v==[INT32_MISSING,4]));
    for n in 0..shared.len() {
        assert!(SiteRecord::decode_solid(&shared[..n], &indiv, &dict).is_err());
    }
    for n in 0..indiv.len() {
        assert!(SiteRecord::decode_solid(&shared, &indiv[..n], &dict).is_err());
    }
    for (offset, value) in [
        (8, 0),
        (20, 2),
        (24, 0),
        (25, 0xf7),
        (28, 0xf1),
        (shared.len() - 1, BT_INT8),
    ] {
        let mut bad = shared.clone();
        bad[offset] = value;
        assert!(
            SiteRecord::decode_solid(&bad, &indiv, &dict).is_err(),
            "shared {offset}"
        );
    }
    for (offset, value) in [(0, 0xf1), (1, 127), (2, 0x25), (3, 1), (4, 6), (7, 0x31)] {
        let mut bad = indiv.clone();
        bad[offset] = value;
        assert!(
            SiteRecord::decode_solid(&shared, &bad, &dict).is_err(),
            "individual {offset}"
        );
    }
    let mut bad = indiv;
    bad.push(0);
    assert!(SiteRecord::decode_solid(&shared, &bad, &dict).is_err());
    Ok(())
}
