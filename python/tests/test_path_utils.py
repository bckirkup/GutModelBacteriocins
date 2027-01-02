"""Tests for gut_ibm_tools.path_utils."""

from __future__ import annotations

from pathlib import Path

import pytest

from gut_ibm_tools.path_utils import (
    PathValidationError,
    prepare_output_directory,
    prepare_output_file,
    replace_file_atomically,
    validate_input_directory,
    validate_input_path,
    validate_input_path_within,
    validate_output_path,
    validate_path_syntax,
    write_text_file,
)


def test_validate_path_syntax_rejects_parent_traversal() -> None:
    with pytest.raises(PathValidationError, match="traversal"):
        validate_path_syntax("../etc/passwd")


def test_validate_path_syntax_rejects_null_byte() -> None:
    with pytest.raises(PathValidationError, match="null byte"):
        validate_path_syntax("safe\0path")


def test_validate_input_path_requires_existing_file(tmp_path: Path) -> None:
    target = tmp_path / "input.h5"
    target.write_bytes(b"data")
    resolved = validate_input_path(target)
    assert resolved == target.resolve()


def test_validate_input_directory_requires_existing_directory(tmp_path: Path) -> None:
    root = tmp_path / "records"
    root.mkdir()
    assert validate_input_directory(root) == root.resolve()

    target = tmp_path / "file.json"
    target.write_text("{}", encoding="utf-8")
    with pytest.raises(PathValidationError, match="not a directory"):
        validate_input_directory(target)

    with pytest.raises(PathValidationError, match="traversal"):
        validate_input_directory(tmp_path / ".." / "escape")


def test_validate_input_directory_accepts_current_directory() -> None:
    assert validate_input_directory(".") == Path.cwd().resolve()


def test_validate_input_directory_accepts_current_directory_with_ampersand(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    workspace = tmp_path / "R&D"
    workspace.mkdir()
    monkeypatch.chdir(workspace)
    assert validate_input_directory(".") == workspace.resolve()


def test_validate_input_path_within_accepts_nested_file(tmp_path: Path) -> None:
    root = tmp_path / "root"
    target = root / "nested" / "input.json"
    target.parent.mkdir(parents=True)
    target.write_text("{}", encoding="utf-8")

    assert validate_input_path_within(root, "nested/input.json") == target


def test_validate_input_path_within_accepts_absolute_file(
    tmp_path: Path,
) -> None:
    root = tmp_path / "root"
    root.mkdir()
    target = root / "input.json"
    target.write_text("{}", encoding="utf-8")

    assert validate_input_path_within(root, target) == target


def test_validate_input_path_within_rejects_absolute_escape(
    tmp_path: Path,
) -> None:
    root = tmp_path / "root"
    root.mkdir()
    outside = tmp_path / "outside.json"
    outside.write_text("{}", encoding="utf-8")

    with pytest.raises(PathValidationError, match="outside trusted root"):
        validate_input_path_within(root, outside)


def test_validate_input_path_within_rejects_traversal(
    tmp_path: Path,
) -> None:
    root = tmp_path / "root"
    root.mkdir()

    with pytest.raises(PathValidationError, match="traversal"):
        validate_input_path_within(root, "nested/../input.json")


def test_validate_input_path_within_rejects_unsafe_segment(
    tmp_path: Path,
) -> None:
    root = tmp_path / "root"
    root.mkdir()

    with pytest.raises(PathValidationError, match="unsafe path segment"):
        validate_input_path_within(root, "unsafe dir/input.json")


def test_validate_input_path_within_rejects_root(
    tmp_path: Path,
) -> None:
    root = tmp_path / "root"
    root.mkdir()

    with pytest.raises(PathValidationError, match="must name a file"):
        validate_input_path_within(root, root)


def test_validate_input_path_within_rejects_symlink_escape(
    tmp_path: Path,
) -> None:
    root = tmp_path / "root"
    root.mkdir()
    outside = tmp_path / "outside.json"
    outside.write_text("{}", encoding="utf-8")
    (root / "link.json").symlink_to(outside)

    with pytest.raises(PathValidationError, match="resolves outside"):
        validate_input_path_within(root, "link.json")


def test_validate_output_path_rejects_symlink_in_world_writable_parent(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    world_dir = tmp_path / "world_writable"
    world_dir.mkdir(mode=0o777)
    real_file = world_dir / "real.h5"
    real_file.write_bytes(b"data")
    link = world_dir / "linked.h5"
    link.symlink_to(real_file)

    monkeypatch.setattr(
        "gut_ibm_tools.path_utils._is_world_writable_directory",
        lambda path: path == world_dir.resolve(),
    )

    with pytest.raises(PathValidationError, match="symlink"):
        validate_output_path(link)


def test_validate_output_path_allows_private_temp_dir(tmp_path: Path) -> None:
    out = tmp_path / "nested" / "output.h5"
    out.parent.mkdir(parents=True)
    assert validate_output_path(out) == out


def test_prepare_output_file_creates_parent_and_validates(tmp_path: Path) -> None:
    out = tmp_path / "nested" / "golden.json"
    prepared = prepare_output_file(out)
    assert prepared == out
    assert out.parent.is_dir()
    out.write_text("{}", encoding="utf-8")
    assert validate_output_path(out) == out


def test_prepare_output_directory_creates_nested(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.chdir(tmp_path)
    created = prepare_output_directory(Path("qa_work") / "0")
    assert created.is_dir()
    assert created.resolve().is_relative_to(tmp_path.resolve())


def test_prepare_output_directory_rejects_traversal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.chdir(tmp_path)
    with pytest.raises(PathValidationError, match="traversal"):
        prepare_output_directory(Path("..") / "escape")


def test_write_text_file_rejects_parent_traversal(tmp_path: Path) -> None:
    with pytest.raises(PathValidationError, match="traversal"):
        write_text_file(tmp_path / ".." / "escape.txt", "data")


def test_write_text_file_rejects_unsafe_segment(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    with pytest.raises(PathValidationError, match="unsafe path segment"):
        write_text_file("unsafe dir/out.txt", "data")


def test_write_text_file_writes_validated_output(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    target = tmp_path / "out" / "result.txt"
    write_text_file(target, "hello")
    assert target.read_text(encoding="utf-8") == "hello"


def test_write_text_file_preserves_previous_on_fsync_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from gut_ibm_tools import path_utils

    monkeypatch.chdir(tmp_path)
    target = tmp_path / "result.txt"
    write_text_file(target, "original")

    def fail_fsync(_file_descriptor: int) -> None:
        raise OSError("simulated interrupted write")

    monkeypatch.setattr(path_utils.os, "fsync", fail_fsync)
    with pytest.raises(OSError, match="interrupted write"):
        write_text_file(target, "replacement")

    assert target.read_text(encoding="utf-8") == "original"
    assert list(tmp_path.iterdir()) == [target]

def test_write_text_file_replaces_output_when_fchmod_unavailable(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    target = tmp_path / "out.txt"
    write_text_file(target, "original", allow_external=True)
    monkeypatch.delattr("os.fchmod")

    write_text_file(target, "replacement", allow_external=True)

    assert target.read_text() == "replacement"


def test_validate_input_path_rejects_symlink_in_world_writable_parent(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    world_dir = tmp_path / "world_writable_read"
    world_dir.mkdir(mode=0o777)
    real_file = world_dir / "real.h5"
    real_file.write_bytes(b"data")
    link = world_dir / "linked.h5"
    link.symlink_to(real_file)

    monkeypatch.setattr(
        "gut_ibm_tools.path_utils._is_world_writable_directory",
        lambda path: path == world_dir.resolve(),
    )

    with pytest.raises(PathValidationError, match="symlink"):
        validate_input_path(link)


def test_validate_input_path_rejects_symlinked_parent_in_world_writable_dir(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    world_dir = tmp_path / "world_parent"
    world_dir.mkdir(mode=0o777)
    real_file = world_dir / "payload.json"
    real_file.write_text("{}", encoding="utf-8")
    parent_link = tmp_path / "parent_link"
    parent_link.symlink_to(world_dir, target_is_directory=True)

    monkeypatch.setattr(
        "gut_ibm_tools.path_utils._is_world_writable_directory",
        lambda path: path == world_dir.resolve(),
    )

    with pytest.raises(PathValidationError, match="symlinked parent"):
        validate_input_path(parent_link / "payload.json")


def test_validate_input_path_rejects_traversal_and_unsafe_segment(
    tmp_path: Path,
) -> None:
    with pytest.raises(PathValidationError, match="traversal"):
        validate_input_path(tmp_path / ".." / "escape.h5")

    with pytest.raises(PathValidationError, match="unsafe path segment"):
        validate_input_path(tmp_path / "unsafe;dir" / "file.h5")

    with pytest.raises(PathValidationError, match="unsafe path segment"):
        validate_input_path(tmp_path / "   " / "file.h5")


def test_validate_input_path_accepts_spaces_and_checkpoint_tuple_names(
    tmp_path: Path,
) -> None:
    spaced_dir = tmp_path / "Wave F2"
    spaced_dir.mkdir(parents=True)
    target = spaced_dir / "checkpoint_(0, 0, 0).h5"
    target.write_bytes(b"h5")

    assert validate_input_path(target) == target.resolve()


def test_validate_input_path_accepts_apostrophe_in_segment(tmp_path: Path) -> None:
    apostrophe_dir = tmp_path / "O'Brien"
    apostrophe_dir.mkdir()
    target = apostrophe_dir / "input.json"
    target.write_text("{}", encoding="utf-8")

    assert validate_input_path(target) == target.resolve()


def test_validate_input_path_accepts_unicode_and_hash_in_segment(tmp_path: Path) -> None:
    artifact_dir = tmp_path / "Montréal Run #2"
    artifact_dir.mkdir()
    target = artifact_dir / "input.json"
    target.write_text("{}", encoding="utf-8")

    assert validate_input_path(target) == target.resolve()


def test_validate_input_path_accepts_relative_and_hidden_segments(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.chdir(tmp_path)
    target = tmp_path / ".cache_dir" / "_input+1@v2=ok.json"
    target.parent.mkdir(parents=True)
    target.write_text("{}", encoding="utf-8")

    assert validate_input_path(Path(".") / ".cache_dir" / "_input+1@v2=ok.json") == target.resolve()


def test_validate_input_path_rejects_missing_and_directory(tmp_path: Path) -> None:
    with pytest.raises(PathValidationError, match="input file not found"):
        validate_input_path(tmp_path / "does_not_exist.json")

    subdir = tmp_path / "not_a_file"
    subdir.mkdir()
    with pytest.raises(PathValidationError, match="not a regular file"):
        validate_input_path(subdir)


def test_replace_file_atomically_replaces_validated_regular_file(tmp_path: Path) -> None:
    source = tmp_path / "source.h5"
    destination = tmp_path / "destination.h5"
    source.write_bytes(b"merged")
    destination.write_bytes(b"old")

    resolved = replace_file_atomically(source, destination)

    assert resolved == destination.resolve()
    assert destination.read_bytes() == b"merged"
    assert not source.exists()


def test_replace_file_atomically_rejects_symlink_destination(tmp_path: Path) -> None:
    source = tmp_path / "source.h5"
    target = tmp_path / "target.h5"
    destination = tmp_path / "destination.h5"
    source.write_bytes(b"merged")
    target.write_bytes(b"target")
    destination.symlink_to(target)

    with pytest.raises(PathValidationError, match="symlink"):
        replace_file_atomically(source, destination)
