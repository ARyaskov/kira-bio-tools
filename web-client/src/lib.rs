use sha2::{Digest, Sha256};

const CHUNK_LIMIT: usize = 1024 * 1024;
static mut INPUT: [u8; CHUNK_LIMIT] = [0; CHUNK_LIMIT];
static mut OUTPUT: [u8; 32] = [0; 32];

#[unsafe(no_mangle)]
pub extern "C" fn input_ptr() -> *mut u8 {
    (&raw mut INPUT).cast()
}

#[unsafe(no_mangle)]
pub extern "C" fn input_limit() -> usize {
    CHUNK_LIMIT
}

#[unsafe(no_mangle)]
pub extern "C" fn sha256(length: usize) -> *const u8 {
    if length > CHUNK_LIMIT {
        return std::ptr::null();
    }
    let bytes = unsafe { std::slice::from_raw_parts(input_ptr(), length) };
    let digest: [u8; 32] = Sha256::digest(bytes).into();
    unsafe { (&raw mut OUTPUT).write(digest) };
    (&raw const OUTPUT).cast()
}
