use std::fs;
use std::path::{Path, PathBuf};

use crate::error::{AppError, ErrorKind, Result};
use crate::io::atomic::{lock_writer, write_atomic};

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
                fs::rename(&staging, &target)?;
                write_atomic(&root.join(CURRENT), name.as_bytes())?;
                Ok((result, name))
            });
            if outcome.is_err() && staging.exists() {
                let _ = fs::remove_dir_all(&staging);
            }
            return outcome;
        }
    }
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
        fs::remove_dir_all(root).unwrap();
    }
}
