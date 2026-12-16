#[path = "../src/io.rs"]
mod cli_io;

use std::io::{self, Cursor};
use std::path::Path;
use std::time::{Duration, Instant};

use cli_io::{ReadError, ReadLimits};

#[test]
fn a_read_stops_at_the_source_limit() {
    let error = cli_io::read_bytes(Cursor::new(b"abcdef"), ReadLimits::new(None, None, Some(5)))
        .expect_err("the sixth byte exceeds the limit");
    assert!(matches!(error, ReadError::TooLong { limit: 5 }));
}

#[test]
fn a_read_stops_at_the_memory_limit() {
    let error = cli_io::read_bytes(Cursor::new(b"abcdef"), ReadLimits::new(None, Some(5), None))
        .expect_err("the sixth byte exceeds the limit");
    assert!(matches!(error, ReadError::MemoryLimitExceeded));
}

#[test]
fn a_read_checks_an_expired_deadline() {
    let error = cli_io::read_bytes(
        Cursor::new(b"x"),
        ReadLimits::new(Some(Instant::now() - Duration::from_secs(1)), None, None),
    )
    .expect_err("the deadline has passed");
    assert!(matches!(error, ReadError::Timeout));
}

#[test]
fn a_text_read_reports_invalid_utf8() {
    let error = cli_io::read_text(Cursor::new([0xff]), ReadLimits::default())
        .expect_err("invalid UTF-8 is a source error");
    assert!(matches!(error, ReadError::InvalidUtf8));
}

#[test]
fn a_path_read_checks_metadata_and_decodes_text() {
    let directory = temporary_directory("path-read");
    let source = directory.join("input.txt");
    std::fs::write(&source, b"hello").expect("the source is writable");
    let error = cli_io::read_path_bytes(&source, ReadLimits::new(None, None, Some(4)))
        .expect_err("metadata exceeds the limit");
    assert!(matches!(error, ReadError::TooLong { limit: 4 }));
    assert_eq!(
        cli_io::read_path_text(&source, ReadLimits::default()).expect("the source is UTF-8"),
        "hello"
    );
    remove_directory(&directory);
}

#[test]
fn an_expired_path_read_stops_before_opening_the_source() {
    let directory = temporary_directory("expired-path-read");
    let source = directory.join("missing.txt");
    let error = cli_io::read_path_bytes(
        &source,
        ReadLimits::new(Some(Instant::now() - Duration::from_secs(1)), None, None),
    )
    .expect_err("the deadline is checked before opening the source");
    assert!(matches!(error, ReadError::Timeout));
    remove_directory(&directory);
}

#[test]
fn an_atomic_write_leaves_the_old_file_on_render_error() {
    let directory = temporary_directory("write-error");
    let destination = directory.join("result.txt");
    std::fs::write(&destination, b"old").expect("the destination is writable");
    let error = cli_io::Staged::new(&destination, None, |_file| {
        Err(io::Error::other("render failed"))
    })
    .expect_err("the renderer failed");
    assert_eq!(error.kind(), io::ErrorKind::Other);
    assert_eq!(
        std::fs::read(&destination).expect("the destination remains"),
        b"old"
    );
    assert_no_temporary_files(&directory);
    remove_directory(&directory);
}

#[test]
fn an_atomic_write_replaces_the_destination() {
    let directory = temporary_directory("write-success");
    let destination = directory.join("result.txt");
    std::fs::write(&destination, b"old").expect("the destination is writable");
    let staged = cli_io::Staged::new(&destination, None, |out| out.write_all(b"new")).unwrap();
    assert_eq!(std::fs::read(&destination).unwrap(), b"old");
    staged.publish().expect("the replacement succeeds");
    assert_eq!(
        std::fs::read(&destination).expect("the destination exists"),
        b"new"
    );
    assert_no_temporary_files(&directory);
    remove_directory(&directory);
}

#[test]
fn an_expired_output_deadline_keeps_the_old_file() {
    let directory = temporary_directory("write-timeout");
    let destination = directory.join("result.txt");
    std::fs::write(&destination, b"old").unwrap();
    let error = cli_io::Staged::new(&destination, Some(Instant::now()), |out| {
        out.write_all(b"new")
    })
    .expect_err("the deadline passed before the write");
    assert_eq!(error.kind(), io::ErrorKind::TimedOut);
    assert_eq!(std::fs::read(&destination).unwrap(), b"old");
    assert_no_temporary_files(&directory);
    remove_directory(&directory);
}

#[cfg(unix)]
#[test]
fn an_existing_symlink_is_not_an_output_file() {
    use std::os::unix::fs::symlink;

    let directory = temporary_directory("symlink-output");
    let destination = directory.join("result.txt");
    let target = directory.join("target.txt");
    std::fs::write(&target, b"old").expect("the target is writable");
    symlink(&target, &destination).expect("the destination is writable");
    let error = cli_io::Staged::new(&destination, None, |out| out.write_all(b"new"))
        .expect_err("a symlink is not a regular output file");
    assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
    assert_eq!(std::fs::read(&target).expect("the target exists"), b"old");
    remove_directory(&directory);
}

#[test]
fn lexical_aliases_are_rejected_as_one_target() {
    let directory = temporary_directory("lexical");
    let destination = directory.join("result.txt");
    let alias = directory.join("nested").join("..").join("result.txt");
    std::fs::create_dir(directory.join("nested")).expect("the nested directory is writable");
    std::fs::write(&destination, b"old").expect("the destination exists");
    assert!(cli_io::same_target(&destination, &alias));
    remove_directory(&directory);
}

#[cfg(unix)]
#[test]
fn existing_symlink_aliases_are_rejected_as_one_target() {
    use std::os::unix::fs::symlink;

    let directory = temporary_directory("symlink");
    let destination = directory.join("result.txt");
    let alias = directory.join("alias.txt");
    std::fs::write(&destination, b"old").expect("the destination exists");
    symlink(&destination, &alias).expect("the alias is writable");
    assert!(cli_io::same_target(&destination, &alias));
    remove_directory(&directory);
}

#[cfg(unix)]
#[test]
fn missing_files_under_one_existing_symlink_parent_are_rejected() {
    use std::os::unix::fs::symlink;

    let directory = temporary_directory("missing-symlink-parent");
    let real = directory.join("real");
    let alias = directory.join("alias");
    std::fs::create_dir(&real).expect("the real directory is writable");
    symlink(&real, &alias).expect("the alias is writable");
    let first = real.join("result.txt");
    let second = alias.join("result.txt");
    assert!(cli_io::same_target(&first, &second));
    remove_directory(&directory);
}

#[cfg(unix)]
#[test]
fn existing_hardlink_aliases_are_rejected_as_one_target() {
    let directory = temporary_directory("hardlink");
    let destination = directory.join("result.txt");
    let alias = directory.join("alias.txt");
    std::fs::write(&destination, b"old").expect("the destination exists");
    std::fs::hard_link(&destination, &alias).expect("the alias is writable");
    assert!(cli_io::same_target(&destination, &alias));
    remove_directory(&directory);
}

#[cfg(windows)]
#[test]
fn windows_case_aliases_are_rejected_as_one_target() {
    let directory = temporary_directory("case");
    let first = directory.join("Foo.txt");
    let second = directory.join("foo.txt");
    std::fs::write(&first, b"old").expect("the destination exists");
    assert!(cli_io::same_target(&first, &second));
    remove_directory(&directory);
}

fn temporary_directory(label: &str) -> std::path::PathBuf {
    let directory =
        std::env::temp_dir().join(format!("sylvester-cli-io-{label}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&directory);
    std::fs::create_dir(&directory).expect("the temporary directory is writable");
    directory
}

fn assert_no_temporary_files(directory: &Path) {
    let entries = std::fs::read_dir(directory)
        .expect("the temporary directory is readable")
        .collect::<Result<Vec<_>, _>>()
        .expect("the directory entries are readable");
    assert!(
        entries
            .iter()
            .all(|entry| { !entry.file_name().to_string_lossy().contains(".sylv-") })
    );
}

fn remove_directory(directory: &Path) {
    std::fs::remove_dir_all(directory).expect("the temporary directory is removable");
}

#[cfg(unix)]
#[test]
fn a_symlink_created_during_rendering_stays_in_place() {
    let directory = temporary_directory("symlink-after-staging");
    let destination = directory.join("result");
    let target = directory.join("old");
    std::fs::write(&target, "before").unwrap();
    let staged =
        cli_io::Staged::new(&destination, None, |writer| writer.write_all(b"new")).unwrap();
    std::os::unix::fs::symlink(&target, &destination).unwrap();
    assert!(staged.publish().is_err());
    assert!(destination.is_symlink());
    assert_eq!(std::fs::read_to_string(target).unwrap(), "before");
    assert_no_temporary_files(&directory);
    remove_directory(&directory);
}

#[test]
fn an_interrupted_read_resumes_without_repeating_input() {
    struct Interrupted(usize);

    impl io::Read for Interrupted {
        fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
            self.0 += 1;
            match self.0 {
                2 => Err(io::ErrorKind::Interrupted.into()),
                1 | 3 => {
                    buffer[0] = self.0 as u8;
                    Ok(1)
                }
                _ => Ok(0),
            }
        }
    }

    let limits = ReadLimits::new(None, Some(2), Some(2));
    assert_eq!(cli_io::read_bytes(Interrupted(0), limits).unwrap(), [1, 3]);
}

#[test]
fn a_read_only_destination_keeps_its_contents() {
    let directory = temporary_directory("read-only");
    let destination = directory.join("result");
    std::fs::write(&destination, b"before").unwrap();
    let original = destination.metadata().unwrap().permissions();
    let mut protected = original.clone();
    protected.set_readonly(true);
    std::fs::set_permissions(&destination, protected).unwrap();
    let result = cli_io::Staged::new(&destination, None, |out| out.write_all(b"after"))
        .and_then(cli_io::Staged::publish);
    std::fs::set_permissions(&destination, original).unwrap();
    assert_no_temporary_files(&directory);
    let contents = std::fs::read(&destination).unwrap();
    remove_directory(&directory);
    assert_eq!(result.unwrap_err().kind(), io::ErrorKind::PermissionDenied);
    assert_eq!(contents, b"before");
}

#[test]
fn a_chunk_boundary_does_not_change_the_next_operations_budget() {
    use std::io::Read;
    let limits = ReadLimits::new(None, Some(2048), None);
    let split = Cursor::new([0; 1024]).chain(Cursor::new([1]));
    let bytes = cli_io::read_bytes(split, limits).unwrap();
    let whole = cli_io::read_bytes(&bytes[..], limits).unwrap();
    assert_eq!(bytes.capacity(), whole.capacity());
}
