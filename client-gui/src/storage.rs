use serde::{Deserialize, Deserializer, Serialize, de::DeserializeOwned};
use std::fs::{self, File};
use std::io::{self, BufReader, Write};
use std::path::Path;

const MIN_RESOURCE_PERCENT: i64 = 5;
const MAX_RESOURCE_PERCENT: i64 = 90;
const DEFAULT_RESOURCE_PERCENT: u8 = 10;

pub fn resource_percent(value: impl Into<i64>) -> u8 {
    value
        .into()
        .clamp(MIN_RESOURCE_PERCENT, MAX_RESOURCE_PERCENT) as u8
}

fn deserialize_resource_percent<'de, D: Deserializer<'de>>(input: D) -> Result<u8, D::Error> {
    i64::deserialize(input).map(resource_percent)
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    pub client_id: String,
    pub client_name: String,
    pub dark: bool,
    pub verbose: bool,
    pub job_directory: String,
    pub server_url: String,
    pub wait_for_work: bool,
    pub server_work_directory: String,
    pub reference_path: String,
    pub index_path: String,
    pub executable_path: String,
    pub worker_index: String,
    pub worker_count: String,
    #[serde(deserialize_with = "deserialize_resource_percent")]
    pub cpu_percent: u8,
    #[serde(deserialize_with = "deserialize_resource_percent")]
    pub ram_percent: u8,
}

impl Default for Settings {
    fn default() -> Self {
        let command = if cfg!(windows) {
            "kira-bt.exe"
        } else {
            "kira-bt"
        };
        let executable_path = std::env::current_exe()
            .ok()
            .map(|path| path.with_file_name(command))
            .filter(|path| path.is_file())
            .map_or_else(
                || command.to_owned(),
                |path| path.to_string_lossy().into_owned(),
            );
        Self {
            client_id: String::new(),
            client_name: String::new(),
            dark: false,
            verbose: false,
            job_directory: String::new(),
            server_url: String::new(),
            wait_for_work: false,
            server_work_directory: String::new(),
            reference_path: String::new(),
            index_path: String::new(),
            executable_path,
            worker_index: "0".to_owned(),
            worker_count: "1".to_owned(),
            cpu_percent: DEFAULT_RESOURCE_PERCENT,
            ram_percent: DEFAULT_RESOURCE_PERCENT,
        }
    }
}

pub fn generate_client_id() -> Result<String, getrandom::Error> {
    let mut bytes = [0u8; 16];
    getrandom::fill(&mut bytes)?;
    bytes[6] = (bytes[6] & 15) | 0x40;
    bytes[8] = (bytes[8] & 63) | 0x80;
    Ok(format!(
        "{:08x}-{:04x}-{:04x}-{:04x}-{:012x}",
        u32::from_be_bytes(bytes[..4].try_into().unwrap()),
        u16::from_be_bytes(bytes[4..6].try_into().unwrap()),
        u16::from_be_bytes(bytes[6..8].try_into().unwrap()),
        u16::from_be_bytes(bytes[8..10].try_into().unwrap()),
        u64::from_be_bytes([
            0, 0, bytes[10], bytes[11], bytes[12], bytes[13], bytes[14], bytes[15]
        ])
    ))
}

pub fn default_client_name(id: &str) -> String {
    let adjectives = ["questioning", "curious", "quiet", "bright"];
    let animals = ["quokka", "otter", "finch", "panda"];
    let mut bytes = id.bytes();
    format!(
        "{}-{}-{id}",
        adjectives[usize::from(bytes.next().unwrap_or_default()) % 4],
        animals[usize::from(bytes.next().unwrap_or_default()) % 4]
    )
}

pub fn valid_client_name(name: &str) -> bool {
    name.len() <= 80
        && name
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_')
}

#[derive(Serialize, Deserialize)]
pub struct RunRecord {
    pub genome: String,
    pub sample: String,
    pub started: String,
    pub seconds: u64,
    pub status: String,
}

pub fn load<T: Default + DeserializeOwned>(path: &Path) -> Result<T, String> {
    match File::open(path) {
        Ok(file) => {
            serde_json::from_reader(BufReader::new(file)).map_err(|error| error.to_string())
        }
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(T::default()),
        Err(error) => Err(error.to_string()),
    }
}

pub fn save(path: &Path, value: &impl Serialize) -> io::Result<()> {
    let directory = path.parent().unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(directory)?;
    let mut file = tempfile::NamedTempFile::new_in(directory)?;
    serde_json::to_writer_pretty(&mut file, value)?;
    writeln!(file)?;
    file.as_file().sync_all()?;
    file.persist(path).map_err(|error| error.error)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preferences_round_trip_and_replace() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("settings.json");
        assert!(!load::<Settings>(&path).unwrap().dark);
        let mut settings = Settings {
            dark: true,
            ..Settings::default()
        };
        save(&path, &settings).unwrap();
        settings.verbose = true;
        settings.cpu_percent = 5;
        settings.ram_percent = 90;
        save(&path, &settings).unwrap();
        let restored: Settings = load(&path).unwrap();
        assert!(restored.dark && restored.verbose);
        assert_eq!((restored.cpu_percent, restored.ram_percent), (5, 90));
    }

    #[test]
    fn resource_percent_defaults_and_preserves_other_preferences() {
        let legacy: Settings = serde_json::from_str(r#"{"worker_index":"2"}"#).unwrap();
        assert_eq!((legacy.cpu_percent, legacy.ram_percent), (10, 10));
        let bounded: Settings =
            serde_json::from_str(r#"{"worker_index":"2","cpu_percent":-10,"ram_percent":300}"#)
                .unwrap();
        assert_eq!(bounded.worker_index, "2");
        assert_eq!((bounded.cpu_percent, bounded.ram_percent), (5, 90));
    }

    #[test]
    fn anonymous_name_uses_the_profile_uuid() {
        let id = generate_client_id().unwrap();
        assert_eq!(id.len(), 36);
        assert_eq!(&id[14..15], "4");
        assert!(matches!(id.as_bytes()[19], b'8' | b'9' | b'a' | b'b'));
        let name = default_client_name(&id);
        assert!(name.ends_with(&id));
        assert!(valid_client_name(&name));
        assert!(!valid_client_name("name\r\nInjected"));
    }
}
