use super::*;

#[test]
fn allele_count_posterior_matches_exhaustive_genotypes() {
    let likelihoods = [[0.2, 0.7, 0.1], [0.1, 0.3, 0.8]];
    let mut counts = [0.0; 5];
    for a in 0..3 {
        for b in 0..3 {
            let heterozygotes = (a == 1) as u32 + (b == 1) as u32;
            counts[a + b] +=
                likelihoods[0][a] * likelihoods[1][b] * 2f64.powi(heterozygotes as i32);
        }
    }
    let binomial = [1.0, 4.0, 6.0, 4.0, 1.0];
    let mut prior = [0.0; 5];
    for (k, value) in prior[..4].iter_mut().enumerate() {
        *value = 1e-3 / (4 - k) as f64;
    }
    prior[4] = 1.0 - prior[..4].iter().sum::<f64>();
    let posterior: Vec<_> = (0..5).map(|k| counts[k] / binomial[k] * prior[k]).collect();
    let normalization = posterior.iter().sum::<f64>();
    let result = spectrum(&likelihoods, false);
    assert!((result.reference - posterior[4] / normalization).abs() < 1e-12);
    let frequency = posterior
        .iter()
        .enumerate()
        .map(|(k, probability)| k as f64 * probability)
        .sum::<f64>()
        / normalization
        / 4.0;
    assert!((result.frequency - frequency).abs() < 1e-12);
}

#[test]
fn incomplete_beta_has_uniform_distribution_limits() {
    for x in [0.0, 0.1, 0.5, 0.9, 1.0] {
        assert!((beta(1.0, 1.0, x) - x).abs() < 1e-12);
    }
}

#[test]
fn typed_consensus_preserves_quality_and_prefix_trimming() {
    use crate::call::mcall::PL_MISSING;
    use crate::call::stream::CallMode;

    let cfg = CallConfig {
        mode: CallMode::Consensus,
        ..Default::default()
    };
    let alleles = ["A", "G", "<*>"];
    let pls = [57, 0, 174, 100, 203, 246];
    let call = call_evidence(&alleles, &pls, &cfg).unwrap().unwrap();
    assert_eq!((call.kept, call.gt, call.gq), (2, Some((0, 1)), 60));
    assert_eq!(float(f64::from(call.qual)), "27.0155");
    assert_eq!(float(f64::from(call.af1.unwrap())), "0.499999");
    assert_eq!(float(f64::from(call.fq)), "30.0194");
    assert_eq!(call.ac1, 1);
    assert!(call.g3.is_none() && call.hwe.is_none());
    let reference = [0, 99, 128, 155, 255, 255];
    let call = call_evidence(&alleles, &reference, &cfg).unwrap().unwrap();
    assert_eq!((call.kept, call.gt, call.gq), (1, Some((0, 0)), 99));
    let indel = call_evidence(&["A", "ACC", "G"], &[100, 85, 0, 140, 155, 95], &cfg)
        .unwrap()
        .unwrap();
    assert_eq!((indel.kept, indel.gt), (3, Some((1, 1))));
    assert_eq!(float(f64::from(indel.qual)), "59.456");
    let missing = call_evidence(&alleles, &[PL_MISSING], &cfg)
        .unwrap()
        .unwrap();
    assert_eq!(missing.gt, None);
    assert!(call_evidence(&alleles, &pls[..3], &cfg).is_err());
    assert!(call_evidence(&alleles[..2], &[0, PL_MISSING, 20], &cfg).is_err());
    assert!(call_evidence(&alleles[..1], &[0], &cfg).is_err());
    let variants = CallConfig {
        variants_only: true,
        ..cfg
    };
    assert!(
        call_evidence(&alleles, &reference, &variants)
            .unwrap()
            .is_none()
    );
}
