use super::*;

#[test]
fn typed_quality_bins_follow_displayed_precision() {
    for value in [0.0f32, 0.99999994, 1., 1.999999, 99.99999, 254.99997, 999.0] {
        let printed = crate::util::fmt_g(f64::from(value)).parse::<f64>().unwrap();
        assert_eq!(displayed_quality(value).floor(), printed.floor());
    }
}
