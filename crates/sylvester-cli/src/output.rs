//! Publication of a command's result and optional certificate.

use std::io::{self, Write};
use std::path::Path;

use super::{Deadline, Fault, bounded_io};
use bounded_io::Staged;

pub(super) fn write_text(
    path: Option<&Path>,
    deadline: &Deadline,
    text: &str,
) -> Result<(), Fault> {
    emit(path, deadline, None, |out| out.write_all(text.as_bytes()))
}

pub(super) fn emit(
    path: Option<&Path>,
    deadline: &Deadline,
    certificate: Option<(&Path, &[u8])>,
    render: impl FnOnce(&mut dyn Write) -> io::Result<()>,
) -> Result<(), Fault> {
    deadline.remaining()?;
    let certificate = certificate
        .map(|(path, bytes)| {
            stage(path, deadline, |out| out.write_all(bytes)).map(|file| (path, file))
        })
        .transpose()?;
    if let Some(path) = path {
        let result = stage(path, deadline, render)?;
        // Both files are complete. Each rename is atomic on its own.
        publish_certificate(certificate, deadline)?;
        return result
            .publish()
            .map_err(|error| write_error(Some(path), error));
    }
    bounded_io::write_checked(io::stdout().lock(), deadline.absolute(), render)
        .map_err(|error| write_error(None, error))?;
    publish_certificate(certificate, deadline)
}

fn publish_certificate(
    certificate: Option<(&Path, Staged<'_>)>,
    deadline: &Deadline,
) -> Result<(), Fault> {
    deadline.remaining()?;
    if let Some((path, file)) = certificate {
        file.publish()
            .map_err(|error| write_error(Some(path), error))?;
    }
    Ok(())
}

fn stage<'a>(
    path: &'a Path,
    deadline: &Deadline,
    render: impl FnOnce(&mut dyn Write) -> io::Result<()>,
) -> Result<Staged<'a>, Fault> {
    Staged::new(path, deadline.absolute(), render).map_err(|error| write_error(Some(path), error))
}

fn write_error(path: Option<&Path>, error: io::Error) -> Fault {
    if error.kind() == io::ErrorKind::TimedOut {
        return Fault::limit("the command passed its deadline");
    }
    match path {
        Some(path) => Fault::io(format!("cannot write {}: {error}", path.display())),
        None => Fault::of_io("cannot write standard output", &error),
    }
}
