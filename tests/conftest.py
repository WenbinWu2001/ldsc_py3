"""Collection markers and shared fixtures for the LDSC test suite."""

import os
from pathlib import Path
import stat
import unittest

import pytest


def pytest_collection_modifyitems(items):
    """Attach broad markers without forcing every unittest-style test to import pytest."""
    for item in items:
        path = str(item.path)
        if any(name in path for name in ("test_formats.py", "test_plink_io.py", "test_ldscore_workflow.py", "test_ref_panel.py", "test_r2_matrix_builder.py", "test_r2_format.py", "test_windows.py")):
            item.add_marker(pytest.mark.io)
        if any(name in path for name in ("test_formats.py", "test_plink_io.py")):
            item.add_marker(pytest.mark.file_format_compat)


@pytest.fixture(autouse=True)
def _tmp_path_for_unittest_classes(request):
    """Give each unittest.TestCase test pytest's per-test ``tmp_path`` as ``self.tmp_path``."""
    if isinstance(request.instance, unittest.TestCase):
        request.instance.tmp_path = request.getfixturevalue("tmp_path")


def _open_inodes():
    """Return the inodes of regular files this process holds open."""
    inodes = set()
    for name in os.listdir("/dev/fd"):
        try:
            info = os.fstat(int(name))
        except (OSError, ValueError):
            continue
        if stat.S_ISREG(info.st_mode):
            inodes.add((info.st_dev, info.st_ino))
    return inodes


@pytest.fixture
def nfs_silly_rename(monkeypatch):
    """Emulate an NFS client's handling of open files that are unlinked.

    Unlinking a file this process still holds open renames it to
    ``.nfs<inode>`` in the same directory instead, keeping the directory
    non-empty; the client deletes it after the last handle closes, which
    ``rmdir`` observes here. Use it to check that code closes every handle
    before removing a directory, as network filesystems such as an HPC
    scratch area require.
    """
    real_unlink, real_rmdir = os.unlink, os.rmdir

    def unlink(path, *, dir_fd=None):
        info = os.stat(path, dir_fd=dir_fd, follow_symlinks=False)
        if (info.st_dev, info.st_ino) in _open_inodes():
            hidden = f".nfs{info.st_ino}" if dir_fd is not None else Path(path).parent / f".nfs{info.st_ino}"
            os.rename(path, hidden, src_dir_fd=dir_fd, dst_dir_fd=dir_fd)
            return
        real_unlink(path, dir_fd=dir_fd)

    def rmdir(path, *, dir_fd=None):
        target = os.open(path, os.O_RDONLY | os.O_DIRECTORY, dir_fd=dir_fd)
        try:
            open_inodes = _open_inodes()
            for name in os.listdir(target):
                if name.startswith(".nfs"):
                    info = os.stat(name, dir_fd=target, follow_symlinks=False)
                    if (info.st_dev, info.st_ino) not in open_inodes:
                        real_unlink(name, dir_fd=target)
        finally:
            os.close(target)
        real_rmdir(path, dir_fd=dir_fd)

    monkeypatch.setattr(os, "unlink", unlink)
    monkeypatch.setattr(os, "rmdir", rmdir)
