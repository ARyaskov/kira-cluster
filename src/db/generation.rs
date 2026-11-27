use std::fs::{self, File};
use std::io::Write;
use std::path::{Path, PathBuf};

use crate::error::{AppError, ErrorKind, Result};
use crate::io::atomic::lock_writer;

pub(crate) const CURRENT: &str = "CURRENT";

pub(crate) fn current(root: &Path) -> Result<Option<String>> {
    match fs::read_to_string(root.join(CURRENT)) {
        Ok(value) => {
            let name = value.trim();
            path(root, Some(name))?;
            Ok(Some(name.to_owned()))
        }
        Err(err) if err.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(err) => Err(AppError::io(
            format!("read database version in {}", root.display()),
            err,
        )),
    }
}

pub(crate) fn path(root: &Path, generation: Option<&str>) -> Result<PathBuf> {
    match generation {
        None => Ok(root.to_owned()),
        Some(name)
            if name.strip_prefix("generation-").is_some_and(|n| {
                n.len() == 16 && n.bytes().all(|byte| byte.is_ascii_hexdigit())
            }) =>
        {
            Ok(root.join(name))
        }
        Some(_) => Err(AppError::new(
            ErrorKind::Parse,
            "invalid database generation name",
        )),
    }
}

pub(crate) fn publish<T>(
    root: &Path,
    prepare: impl FnOnce(&Path) -> Result<T>,
) -> Result<(T, String)> {
    let _lock = lock_writer(root)?;
    let mut id = current(root)?
        .map(|name| {
            u64::from_str_radix(&name["generation-".len()..], 16).expect("validated generation")
        })
        .unwrap_or(0);
    loop {
        id = id.checked_add(1).ok_or_else(|| {
            AppError::new(ErrorKind::Validation, "database generation space exhausted")
        })?;
        let name = format!("generation-{id:016x}");
        let target = root.join(&name);
        let staging = target.with_extension("staging");
        if !target.try_exists()? && !staging.try_exists()? {
            fs::create_dir(&staging)?;
            let outcome = prepare(&staging).and_then(|result| {
                for entry in fs::read_dir(&staging)? {
                    File::options()
                        .write(true)
                        .open(entry?.path())?
                        .sync_all()?;
                }
                sync_directory(&staging)?;
                fs::rename(&staging, &target)?;
                sync_directory(root)?;
                publish_current(root, &name)?;
                Ok((result, name))
            });
            if outcome.is_err() && staging.exists() {
                let _ = fs::remove_dir_all(&staging);
            }
            return outcome;
        }
    }
}

#[cfg(unix)]
fn sync_directory(path: &Path) -> Result<()> {
    File::open(path)?.sync_all()?;
    Ok(())
}

#[cfg(not(unix))]
fn sync_directory(_path: &Path) -> Result<()> {
    Ok(())
}

fn publish_current(root: &Path, name: &str) -> Result<()> {
    let staged_pointer = root.join("CURRENT.tmp");
    let mut pointer = File::create(&staged_pointer)?;
    pointer.write_all(name.as_bytes())?;
    pointer.sync_all()?;
    drop(pointer);
    fs::rename(staged_pointer, root.join(CURRENT))?;
    sync_directory(root)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn failed_generation_never_becomes_current() {
        let root = std::env::temp_dir().join(format!("kira_db_publish_{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        publish(&root, |dir| Ok(fs::write(dir.join("first"), b"original")?)).unwrap();
        let old = current(&root).unwrap().unwrap();
        let err = publish(&root, |dir| -> Result<()> {
            fs::write(dir.join("first"), b"replacement")?;
            Err(AppError::new(ErrorKind::Io, "injected preparation failure"))
        });
        assert!(err.is_err());
        assert_eq!(current(&root).unwrap().as_deref(), Some(old.as_str()));
        assert_eq!(fs::read(root.join(old).join("first")).unwrap(), b"original");
        // Fail after promoting the new directory but before replacing CURRENT.
        let blocked_pointer = root.join("CURRENT.tmp");
        fs::create_dir(&blocked_pointer).unwrap();
        assert!(publish(&root, |dir| Ok(fs::write(dir.join("first"), b"orphaned")?)).is_err());
        assert_eq!(
            current(&root).unwrap().as_deref(),
            Some("generation-0000000000000001")
        );
        assert_eq!(
            fs::read(root.join("generation-0000000000000002/first")).unwrap(),
            b"orphaned"
        );
        fs::remove_dir(blocked_pointer).unwrap();
        let (_, generation) =
            publish(&root, |dir| Ok(fs::write(dir.join("first"), b"retried")?)).unwrap();
        assert_eq!(generation, "generation-0000000000000003");
        assert_eq!(
            fs::read(root.join(generation).join("first")).unwrap(),
            b"retried"
        );
        fs::remove_dir_all(root).unwrap();
    }
}
