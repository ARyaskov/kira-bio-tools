use super::*;
use kira_kv_engine::{Index, IndexBuilder, IndexConfig};

fn build_export(keys: &[u64]) -> (Index, GpuExport) {
    let key_bytes: Vec<[u8; 8]> = keys.iter().map(|k| k.to_le_bytes()).collect();
    let mut config = IndexConfig::default();
    config.mph_config.use_aes_hash = false;
    let index = IndexBuilder::new()
        .with_config(config)
        .build_index_ref(&key_bytes)
        .expect("build index");
    let index = Index::from_bytes(&index.to_bytes().expect("serialize index"))
        .expect("reload serialized index");
    let export = index.gpu_export().expect("export non-AES MPH");
    (index, export)
}

/// Cross-validation: simulator's `Found(idx)` must equal `Index::lookup_u64`.
#[test]
fn simulator_matches_cpu_index_on_built_keys() {
    let mut keys: Vec<u64> = (0..1024u64)
        .map(|i| i.wrapping_mul(0x9E37_79B9_7F4A_7C15))
        .collect();
    keys.sort_unstable();
    keys.dedup();
    let (index, export) = build_export(&keys);

    for &key in &keys {
        let cpu = index.lookup_u64(key).expect("cpu lookup");
        let sim = lookup_u64(&export, key);
        assert_eq!(
            sim,
            GpuLookup::Found(cpu as u32),
            "simulator/CPU divergence for key 0x{key:016x}: cpu={cpu}, sim={sim:?}"
        );
    }
}

/// kira_kv_engine splits above ~32768 keys, so a real-sized index takes
/// the partitioned path: part selector, per-part salt, bucket/slot offsets.
#[test]
fn simulator_matches_cpu_index_across_partitions() {
    let mut keys: Vec<u64> = (0..200_000u64)
        .map(|i| i.wrapping_mul(0x9E37_79B9_7F4A_7C15))
        .collect();
    keys.sort_unstable();
    keys.dedup();
    let (index, export) = build_export(&keys);
    assert!(
        export.parts.len() > 1,
        "expected a multi-part index, got {} part(s)",
        export.parts.len()
    );

    for &key in &keys {
        let cpu = index.lookup_u64(key).expect("cpu lookup");
        let sim = lookup_u64(&export, key);
        assert_eq!(
            sim,
            GpuLookup::Found(cpu as u32),
            "simulator/CPU divergence for key 0x{key:016x}: cpu={cpu}, sim={sim:?}"
        );
    }
}

/// Negative-lookup correctness: a key NOT in the build set must be
/// rejected by either bloom or fingerprint.
#[test]
fn simulator_rejects_foreign_keys() {
    let keys: Vec<u64> = (0..512u64).map(|i| i * 2).collect();
    let (_, export) = build_export(&keys);

    let mut found = 0;
    for k in (1..512u64).step_by(2).take(256) {
        if matches!(lookup_u64(&export, k), GpuLookup::Found(_)) {
            found += 1;
        }
    }
    assert!(
        found <= 1,
        "expected ≈0 foreign-key false positives, got {found}"
    );
}

/// The bloom lane shift comes from the export: 26 for filters built here.
/// Hardcoding the legacy 27 would drop real keys at the prefilter.
#[test]
fn bloom_uses_the_exported_bit_shift() {
    let keys: Vec<u64> = (0..4096u64)
        .map(|i| i.wrapping_mul(0xD6E8_FEB8_6659_FD93))
        .collect();
    let (_, export) = build_export(&keys);
    let bloom = export.bloom.as_ref().expect("export Bloom prefilter");
    assert_eq!(bloom.bit_shift, 26, "0.6.3 builds a 6-bit lane index");
    for &key in &keys {
        assert!(
            bloom_contains(bloom, canonical_u64(key, export.prehash_seed)),
            "bloom rejected a key that was built into it: 0x{key:016x}"
        );
    }
}
