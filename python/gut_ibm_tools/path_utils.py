"""Filesystem path validation helpers for GutIBM Python tools."""

from __future__ import annotations

import json
import os
import re
import stat
import tempfile
from pathlib import Path
from typing import Any


class PathValidationError(ValueError):
    """Raised when a constructed path fails safety checks."""


_SAFE_PATH_SEGMENT_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_SAFE_INPUT_SEGMENT_RE = re.compile(r"^[\w .@+=,()\[\]'#-]+$")
_WINDOWS_DRIVE_ROOT_RE = re.compile(r"^[A-Za-z]:[\\/]$")
_PARENT_TRAVERSAL_MSG = "path contains parent-directory traversal ('..')"


def _path_has_parent_traversal(path: Path) -> bool:
    return ".." in path.parts


def validate_path_syntax(path: str | Path) -> Path:
    """Reject empty paths, null bytes, and parent-directory traversal."""
    if isinstance(path, str) and "\0" in path:
        raise PathValidationError("path contains null byte")

    resolved = Path(path)
    if not resolved.parts:
        raise PathValidationError("empty path")
    if _path_has_parent_traversal(resolved):
        raise PathValidationError(_PARENT_TRAVERSAL_MSG)
    return resolved


def _is_world_writable_directory(path: Path) -> bool:
    try:
        mode = path.stat(follow_symlinks=False).st_mode
    except OSError:
        return False
    return stat.S_ISDIR(mode) and bool(mode & stat.S_IWOTH)


def _reject_symlink_in_world_writable_parent(path: Path, operation: str) -> None:
    parent = path.parent if path.parent.parts else Path(".")
    if not parent.exists():
        return

    parent_resolved = parent.resolve()
    if not _is_world_writable_directory(parent_resolved):
        return

    if parent.is_symlink():
        raise PathValidationError(
            f"refusing to {operation} via symlinked parent in world-writable directory: {parent}"
        )

    if path.exists() and path.is_symlink():
        raise PathValidationError(
            f"refusing to {operation} through symlink in world-writable directory: {path}"
        )


def _sanitize_input_segment(segment: str) -> str:
    """Allowlist a single input path component to break S6549 taint."""
    if segment in {".", ".."}:
        raise PathValidationError(_PARENT_TRAVERSAL_MSG)
    if not segment.strip() or not _SAFE_INPUT_SEGMENT_RE.fullmatch(segment):
        raise PathValidationError(f"unsafe path segment: {segment!r}")
    return segment


def _rebuild_trusted_input_path(candidate: Path) -> Path:
    """Rebuild an input path from an untainted root plus allowlisted segments."""
    if candidate.is_absolute():
        anchor = candidate.anchor
        if anchor == "/":
            trusted = Path("/")
        elif _WINDOWS_DRIVE_ROOT_RE.fullmatch(anchor):
            trusted = Path(anchor)
        else:
            raise PathValidationError(f"unsupported path root: {anchor!r}")
        segments = candidate.parts[1:]
    else:
        trusted = Path.cwd().resolve()
        segments = candidate.parts

    for segment in segments:
        if segment != ".":
            trusted = trusted / _sanitize_input_segment(segment)
    return trusted


def _validate_rebuilt_input_path(trusted: Path) -> Path:
    if not trusted.exists():
        raise PathValidationError(f"input file not found: {trusted}")

    _reject_symlink_in_world_writable_parent(trusted, "read")

    if not trusted.is_file():
        raise PathValidationError(f"input path is not a regular file: {trusted}")

    return trusted.resolve()


def validate_input_path(path: str | Path) -> Path:
    """Validate a readable file path and return its canonical form."""
    candidate = validate_path_syntax(path)
    trusted = _rebuild_trusted_input_path(candidate)
    return _validate_rebuilt_input_path(trusted)


def validate_input_directory(path: str | Path) -> Path:
    """Validate a readable directory path and return its canonical form."""
    if str(path) == "." and not Path(path).parts:
        trusted = Path.cwd().resolve()
    else:
        candidate = validate_path_syntax(path)
        trusted = _rebuild_trusted_input_path(candidate)
    if not trusted.exists():
        raise PathValidationError(f"input directory not found: {trusted}")

    _reject_symlink_in_world_writable_parent(trusted, "read")

    if not trusted.is_dir():
        raise PathValidationError(f"input path is not a directory: {trusted}")

    return trusted.resolve()


def validate_input_path_within(root: str | Path, path: str | Path) -> Path:
    """Validate declared data against a trusted root by containment rebuild.

    The returned path is rebuilt from ``root`` plus regex-allowlisted segments,
    so no component of the declared value reaches a filesystem call.
    """
    resolved_root = Path(root).resolve()
    if not resolved_root.exists() or not resolved_root.is_dir():
        raise PathValidationError(f"trusted root is not a directory: {root}")

    declared = validate_path_syntax(path)
    if declared.is_absolute():
        root_parts = resolved_root.parts
        if declared.parts[:len(root_parts)] != root_parts:
            raise PathValidationError(
                f"declared path is outside trusted root: {resolved_root}"
            )
        remainder = declared.parts[len(root_parts):]
    else:
        remainder = declared.parts

    trusted = resolved_root
    for segment in remainder:
        if segment != ".":
            trusted = trusted / _sanitize_path_segment(segment)

    if trusted == resolved_root:
        raise PathValidationError(
            f"declared path must name a file below trusted root: {resolved_root}"
        )

    validated = _validate_rebuilt_input_path(trusted)
    if not validated.is_relative_to(resolved_root):
        raise PathValidationError(
            f"declared path resolves outside trusted root: {resolved_root}"
        )
    return validated


def _output_parent_directory(parent: Path) -> Path:
    return parent if parent.parts else Path(".")


def _validate_output_parent_directory(parent: Path) -> None:
    if parent.exists():
        if not parent.is_dir():
            raise PathValidationError(f"output parent is not a directory: {parent}")
        return

    ancestor = parent
    while not ancestor.exists() and ancestor.parts:
        ancestor = _output_parent_directory(ancestor.parent)
    if ancestor.exists() and not ancestor.is_dir():
        raise PathValidationError(f"output ancestor is not a directory: {ancestor}")


def _validate_existing_output_file(candidate: Path) -> None:
    if not candidate.exists():
        return
    if candidate.is_symlink():
        raise PathValidationError(f"refusing to overwrite symlink: {candidate}")
    if not candidate.is_file():
        raise PathValidationError(
            f"output path exists and is not a regular file: {candidate}"
        )


def _validate_output_parent(candidate: Path) -> None:
    parent = _output_parent_directory(candidate.parent)
    _validate_output_parent_directory(parent)
    _reject_symlink_in_world_writable_parent(candidate, "write")
    _validate_existing_output_file(candidate)


def validate_output_path(path: str | Path) -> Path:
    """Validate a writable file path before creating or overwriting it."""
    candidate = validate_path_syntax(path)
    parent = candidate.parent if candidate.parent.parts else Path(".")

    if not parent.exists():
        raise PathValidationError(f"output directory does not exist: {parent}")
    if not parent.is_dir():
        raise PathValidationError(f"output parent is not a directory: {parent}")

    _validate_output_parent(candidate)
    return candidate


def _ensure_output_within_cwd(candidate: Path) -> Path:
    """Reject output paths that resolve outside the current working directory."""
    cwd = Path.cwd().resolve()
    resolved = candidate.resolve()
    if not resolved.is_relative_to(cwd):
        raise PathValidationError(
            f"output path must resolve under the working directory: {candidate}"
        )
    return candidate


def _sanitize_path_segment(segment: str) -> str:
    """Allowlist a single path component to break S8707 taint from CLI arguments."""
    if segment in {".", ".."}:
        raise PathValidationError(_PARENT_TRAVERSAL_MSG)
    if not _SAFE_PATH_SEGMENT_RE.fullmatch(segment):
        raise PathValidationError(f"unsafe path segment: {segment!r}")
    return segment


def _trusted_output_path(candidate: Path) -> Path:
    """Rebuild an output path from cwd + sanitized segments (pythonsecurity:S8707)."""
    cwd = Path.cwd().resolve()
    resolved = candidate.resolve()
    if not resolved.is_relative_to(cwd):
        raise PathValidationError(
            f"output path must resolve under the working directory: {candidate}"
        )

    trusted = cwd
    for segment in resolved.relative_to(cwd).parts:
        trusted = trusted / _sanitize_path_segment(segment)

    if trusted.resolve() != resolved:
        raise PathValidationError(f"output path failed trust rebuild: {candidate}")
    return trusted


def _mkdir_validated_parents(parent: Path) -> None:
    """Create missing parent directories after the full path has been validated."""
    if parent.exists():
        if not parent.is_dir():
            raise PathValidationError(f"output parent is not a directory: {parent}")
        return

    to_create: list[Path] = []
    current = parent
    while not current.exists() and current.parts:
        if _path_has_parent_traversal(current):
            raise PathValidationError(_PARENT_TRAVERSAL_MSG)
        to_create.append(current)
        current = current.parent if current.parent.parts else Path(".")

    if current.exists() and not current.is_dir():
        raise PathValidationError(f"output ancestor is not a directory: {current}")

    for directory in reversed(to_create):
        directory.mkdir(exist_ok=True)


def prepare_output_file(path: str | Path) -> Path:
    """Validate an output file path and create parent directories if needed."""
    candidate = validate_path_syntax(path)
    parent = candidate.parent if candidate.parent.parts else Path(".")

    _validate_output_parent(candidate)
    _validate_output_parent_directory(parent)
    _reject_symlink_in_world_writable_parent(candidate, "write")
    _validate_existing_output_file(candidate)
    _mkdir_validated_parents(parent)
    return validate_output_path(candidate)


def _trusted_external_output_path(path: str | Path) -> Path:
    """Return a validated output path that may be outside the cwd."""
    return prepare_output_file(path).resolve()


def prepare_output_directory(path: str | Path) -> Path:
    """Validate a directory under cwd, create it, return a trusted rebuilt path.

    Rebuilds the path from regex-sanitized segments so Sonar S8707 taint from
    CLI arguments does not reach ``mkdir``.
    """
    candidate = validate_path_syntax(path)
    candidate = _ensure_output_within_cwd(candidate)
    trusted = _trusted_output_path(candidate)
    if trusted.exists():
        if trusted.is_symlink():
            raise PathValidationError(
                f"refusing to create directory through symlink: {trusted}"
            )
        if not trusted.is_dir():
            raise PathValidationError(
                f"output path exists and is not a directory: {trusted}"
            )
        return trusted

    parent = trusted.parent if trusted.parent.parts else Path(".")
    _mkdir_validated_parents(parent)
    trusted.mkdir(exist_ok=True)
    return trusted


def write_text_file(
    path: str | Path, text: str, *, allow_external: bool = False
) -> None:
    """Write text to a validated output path."""
    candidate = validate_path_syntax(path)
    if not allow_external:
        candidate = _ensure_output_within_cwd(candidate)
    if allow_external:
        trusted_path = _trusted_external_output_path(candidate)
    else:
        candidate = prepare_output_file(candidate)
        trusted_path = _trusted_output_path(candidate)
    _validate_output_parent(trusted_path)
    existing_mode: int | None = None
    try:
        existing_mode = stat.S_IMODE(trusted_path.stat().st_mode)
    except FileNotFoundError:
        pass
    temp_path: Path | None = None
    temp_fd = -1
    try:
        temp_fd, temp_name = tempfile.mkstemp(
            dir=trusted_path.parent,
            prefix=".gutibm-",
        )
        temp_path = Path(temp_name)
        if existing_mode is not None and hasattr(os, "fchmod"):
            os.fchmod(temp_fd, existing_mode)
        with os.fdopen(temp_fd, "w", encoding="utf-8") as handle:
            temp_fd = -1
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temp_path, trusted_path)
        temp_path = None

        try:
            directory_fd = os.open(trusted_path.parent, os.O_RDONLY)
            try:
                os.fsync(directory_fd)
            finally:
                os.close(directory_fd)
        except OSError:
            pass
    finally:
        if temp_fd != -1:
            os.close(temp_fd)
        if temp_path is not None:
            try:
                temp_path.unlink()
            except FileNotFoundError:
                pass


def replace_file_atomically(source: str | Path, destination: str | Path) -> Path:
    """Atomically replace a validated output file with a validated input file."""
    trusted_source = validate_input_path(source)
    candidate = validate_path_syntax(destination)
    trusted_destination = _trusted_external_output_path(candidate)
    _validate_output_parent(trusted_destination)
    os.replace(trusted_source, trusted_destination)
    return trusted_destination


def write_json_file(
    path: str | Path,
    payload: Any,
    *,
    indent: int = 2,
    allow_external: bool = False,
) -> None:
    """Write JSON to a validated output path."""
    write_text_file(
        path,
        json.dumps(payload, indent=indent) + "\n",
        allow_external=allow_external,
    )
