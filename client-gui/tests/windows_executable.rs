#![cfg(windows)]

#[test]
fn executable_uses_the_windows_gui_subsystem() {
    let executable = std::fs::read(env!("CARGO_BIN_EXE_kira-bt-distributed-client")).unwrap();
    assert_eq!(&executable[..2], b"MZ");
    let pe = u32::from_le_bytes(executable[0x3c..0x40].try_into().unwrap()) as usize;
    assert_eq!(&executable[pe..pe + 4], b"PE\0\0");
    let optional_header = pe + 24;
    let subsystem = u16::from_le_bytes(
        executable[optional_header + 68..optional_header + 70]
            .try_into()
            .unwrap(),
    );
    const WINDOWS_GUI_SUBSYSTEM: u16 = 2;
    assert_eq!(subsystem, WINDOWS_GUI_SUBSYSTEM);
}
