use core::fmt::NumBuffer;

/// htslib's `kputd`: `%g` with six significant digits, as bcftools prints
/// every float (QUAL, Float INFO and FORMAT values).
pub fn fmt_g(v: f64) -> String {
    let mut s = String::with_capacity(16);
    push_g(&mut s, v);
    s
}

/// [`fmt_g`] appended to `out`.
pub fn push_g(out: &mut String, v: f64) {
    if v == 0.0 {
        out.push_str(if v.is_sign_negative() { "-0" } else { "0" });
        return;
    }
    if v.is_nan() {
        out.push_str("nan");
        return;
    }
    let d = if v < 0.0 {
        out.push('-');
        -v
    } else {
        v
    };
    if d.is_infinite() {
        out.push_str("inf");
        return;
    }
    if !(0.0001..=999999.0).contains(&d) {
        push_percent_g(out, d);
        return;
    }
    // Six significant digits: rint(d * 10^k), k by magnitude, as kputd does.
    const LIMIT: [f64; 9] = [
        0.001, 0.01, 0.1, 1.0, 10.0, 100.0, 1000.0, 10000.0, 100000.0,
    ];
    const SCALE: [f64; 10] = [1e9, 1e8, 1e7, 1e6, 1e5, 1e4, 1e3, 1e2, 1e1, 1.0];
    let idx = LIMIT.iter().position(|&l| d < l).unwrap_or(9);
    let k = 9 - idx;
    let i = (d * SCALE[idx]).round_ties_even() as u64;
    let mut buf = NumBuffer::new();
    let digits = i.format_into(&mut buf);
    if k == 0 {
        out.push_str(digits);
        return;
    }
    let (int_part, frac) = if digits.len() > k {
        digits.split_at(digits.len() - k)
    } else {
        ("", digits)
    };
    out.push_str(if int_part.is_empty() { "0" } else { int_part });
    let frac = frac.trim_end_matches('0');
    if frac.is_empty() {
        return;
    }
    out.push('.');
    for _ in digits.len()..k {
        out.push('0');
    }
    out.push_str(frac);
}

/// C `%g` for a positive finite value outside kputd's fixed range.
fn push_percent_g(out: &mut String, d: f64) {
    let sci = format!("{:.5e}", d);
    let (mant, exp) = sci.split_once('e').unwrap_or((sci.as_str(), "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    if (-4..6).contains(&exp) {
        let s = format!("{:.*}", (5 - exp) as usize, d);
        out.push_str(if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.')
        } else {
            &s
        });
    } else {
        out.push_str(if mant.contains('.') {
            mant.trim_end_matches('0').trim_end_matches('.')
        } else {
            mant
        });
        out.push('e');
        out.push(if exp < 0 { '-' } else { '+' });
        let e = exp.unsigned_abs();
        if e < 10 {
            out.push('0');
        }
        out.push_str(e.format_into(&mut NumBuffer::new()));
    }
}

/// `erfc` as in fdlibm `s_erf.c` (the algorithm behind glibc and msvcrt).
pub fn erfc(x: f64) -> f64 {
    const TINY: f64 = 1e-300;
    const ERX: f64 = 8.450_629_115_104_675e-1;
    const PP: [f64; 5] = [
        1.283_791_670_955_125_6e-1,
        -3.250_421_072_470_015e-1,
        -2.848_174_957_559_851e-2,
        -5.770_270_296_489_442e-3,
        -2.376_301_665_665_016_3e-5,
    ];
    const QQ: [f64; 5] = [
        3.979_172_239_591_553_5e-1,
        6.502_224_998_876_73e-2,
        5.081_306_281_875_766e-3,
        1.324_947_380_043_216_4e-4,
        -3.960_228_278_775_368e-6,
    ];
    const PA: [f64; 7] = [
        -2.362_118_560_752_659_4e-3,
        4.148_561_186_837_483_3e-1,
        -3.722_078_760_357_013e-1,
        3.183_466_199_011_617_5e-1,
        -1.108_946_942_823_966_8e-1,
        3.547_830_432_561_823_6e-2,
        -2.166_375_594_868_791e-3,
    ];
    const QA: [f64; 6] = [
        1.064_208_804_008_442_3e-1,
        5.403_979_177_021_71e-1,
        7.182_865_441_419_627e-2,
        1.261_712_198_087_616_4e-1,
        1.363_708_391_202_905e-2,
        1.198_449_984_679_910_7e-2,
    ];
    const RA: [f64; 8] = [
        -9.864_944_034_847_148e-3,
        -6.938_585_727_071_818e-1,
        -1.055_862_622_532_329_1e1,
        -6.237_533_245_032_600_6e1,
        -1.623_966_694_625_734_7e2,
        -1.846_050_929_067_110_4e2,
        -8.128_743_550_630_66e1,
        -9.814_329_344_169_145,
    ];
    const SA: [f64; 8] = [
        1.965_127_166_743_925_7e1,
        1.376_577_541_435_190_4e2,
        4.345_658_774_752_292_3e2,
        6.453_872_717_332_679e2,
        4.290_081_400_275_678_3e2,
        1.086_350_055_417_794_4e2,
        6.570_249_770_319_282,
        -6.042_441_521_485_81e-2,
    ];
    const RB: [f64; 7] = [
        -9.864_942_924_700_1e-3,
        -7.992_832_376_805_23e-1,
        -1.775_795_491_775_475_2e1,
        -1.606_363_848_558_219_2e2,
        -6.375_664_433_683_896e2,
        -1.025_095_131_611_077_2e3,
        -4.835_191_916_086_514e2,
    ];
    const SB: [f64; 7] = [
        3.033_806_074_348_246e1,
        3.257_925_129_965_739e2,
        1.536_729_586_084_437e3,
        3.199_858_219_508_595_5e3,
        2.553_050_406_433_164_4e3,
        4.745_285_412_069_553_7e2,
        -2.244_095_244_658_582e1,
    ];
    let hx = (x.to_bits() >> 32) as i32;
    let ix = hx & 0x7fff_ffff;
    if ix >= 0x7ff0_0000 {
        return (((hx as u32) >> 31) << 1) as f64 + 1.0 / x;
    }
    if ix < 0x3feb_0000 {
        if ix < 0x3c70_0000 {
            return 1.0 - x;
        }
        let z = x * x;
        let r = PP[0] + z * (PP[1] + z * (PP[2] + z * (PP[3] + z * PP[4])));
        let s = 1.0 + z * (QQ[0] + z * (QQ[1] + z * (QQ[2] + z * (QQ[3] + z * QQ[4]))));
        let y = r / s;
        if hx < 0x3fd0_0000 {
            return 1.0 - (x + x * y);
        }
        let mut r = x * y;
        r += x - 0.5;
        return 0.5 - r;
    }
    if ix < 0x3ff4_0000 {
        let s = x.abs() - 1.0;
        let p =
            PA[0] + s * (PA[1] + s * (PA[2] + s * (PA[3] + s * (PA[4] + s * (PA[5] + s * PA[6])))));
        let q =
            1.0 + s * (QA[0] + s * (QA[1] + s * (QA[2] + s * (QA[3] + s * (QA[4] + s * QA[5])))));
        if hx >= 0 {
            let z = 1.0 - ERX;
            return z - p / q;
        }
        let z = ERX + p / q;
        return 1.0 + z;
    }
    if ix < 0x403c_0000 {
        let ax = x.abs();
        let s = 1.0 / (ax * ax);
        let (r, ss);
        if ix < 0x4006_db6d {
            r = RA[0]
                + s * (RA[1]
                    + s * (RA[2]
                        + s * (RA[3] + s * (RA[4] + s * (RA[5] + s * (RA[6] + s * RA[7]))))));
            ss = 1.0
                + s * (SA[0]
                    + s * (SA[1]
                        + s * (SA[2]
                            + s * (SA[3] + s * (SA[4] + s * (SA[5] + s * (SA[6] + s * SA[7])))))));
        } else {
            if hx < 0 && ix >= 0x4018_0000 {
                return 2.0 - TINY;
            }
            r = RB[0]
                + s * (RB[1] + s * (RB[2] + s * (RB[3] + s * (RB[4] + s * (RB[5] + s * RB[6])))));
            ss = 1.0
                + s * (SB[0]
                    + s * (SB[1]
                        + s * (SB[2] + s * (SB[3] + s * (SB[4] + s * (SB[5] + s * SB[6]))))));
        }
        let z = f64::from_bits(ax.to_bits() & 0xffff_ffff_0000_0000);
        let rr = (-z * z - 0.5625).exp() * ((z - ax) * (z + ax) + r / ss).exp();
        return if hx > 0 { rr / ax } else { 2.0 - rr / ax };
    }
    if hx > 0 { TINY * TINY } else { 2.0 - TINY }
}
