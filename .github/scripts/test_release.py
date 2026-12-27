"""Exercise the release gates in an isolated repository without publishing."""

import contextlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import check_release as release


class ReleaseTests(unittest.TestCase):
    def setUp(self):
        work = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(contextlib.chdir(work))
        self.git("init", "--quiet", "--initial-branch=main")
        self.first = self.commit("0.4.0")
        self.git("tag", "0.4.0")
        self.git("tag", "-a", "v0.4.0", "-m", "Test annotated release")
        self.main = self.commit("0.5.0")
        self.git("update-ref", "refs/remotes/origin/main", self.main)

    def git(self, *args):
        return release.git("-c", "user.name=Test", "-c", "user.email=test@example.invalid",
                           "-c", "commit.gpgsign=false", "-c", "tag.gpgsign=false", *args)

    def commit(self, version, name="kira-scio"):
        Path("Cargo.toml").write_text(
            f'[package]\nname = "{name}"\nversion = "{version}"\n', encoding="utf-8"
        )
        self.git("add", "Cargo.toml")
        self.git("commit", "--quiet", "-m", "Set test version")
        return self.git("rev-parse", "HEAD")

    def test_manual_selection_reads_tagged_manifest_and_peels_tags(self):
        for tag in ("v0.4.0", "0.4.0"):
            self.assertEqual(release.resolve(tag), (self.first, "0.4.0"))
        self.git("checkout", "--quiet", "--detach", self.first)
        self.assertEqual(release.resolve("0.4.0", self.first, publishing=True)[0], self.first)

    def test_wrong_revision_or_moved_tag_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "checkout"):
            release.resolve("v0.4.0", self.first, publishing=True)
        self.git("tag", "-f", "v0.4.0", self.main)
        with self.assertRaisesRegex(ValueError, "expected commit"):
            release.resolve("v0.4.0", self.first)

    def test_unmerged_commit_is_rejected(self):
        self.commit("0.6.0")
        self.git("tag", "v0.6.0")
        with self.assertRaises(subprocess.CalledProcessError):
            release.resolve("v0.6.0")

    def test_invalid_tag_version_and_package_are_rejected(self):
        for tag in ("--help", "v0.4.0-rc.1", "0.4.0+build", "v0.04.0", "v0.4.0\n"):
            with self.assertRaises(ValueError):
                release.resolve(tag)
        self.git("tag", "v0.7.0")
        with self.assertRaisesRegex(ValueError, "manifest"):
            release.resolve("v0.7.0")
        other = self.commit("0.8.0", "other")
        self.git("update-ref", "refs/remotes/origin/main", other)
        self.git("tag", "v0.8.0")
        with self.assertRaisesRegex(ValueError, "manifest"):
            release.resolve("v0.8.0")

    def test_existing_version_is_skipped_even_when_yanked(self):
        for yanked in (True, False):
            index = json.dumps({"name": "kira-scio", "vers": "0.4.0", "yanked": yanked})
            self.assertFalse(release.available(index, "0.4.0"))
            self.assertTrue(release.available(index, "0.5.0"))
        for invalid in ("", "[]", "bad", "{}", '{"name":"other","vers":"1.0.0"}', index+"\n{}"):
            with self.assertRaises(ValueError):
                release.available(invalid, "0.5.0")

    def test_job_outputs_use_the_selected_commit(self):
        output = Path("output")
        original = subprocess.check_output

        def respond(command, **kwargs):
            if command[0] == "curl":
                self.assertEqual(command[-1], release.INDEX)
                return b'{"name":"kira-scio","vers":"0.3.0"}\n'
            return original(command, **kwargs)

        env = {"RELEASE_TAG": "v0.4.0", "EXPECTED_REVISION": "", "PUBLISHING": "false",
               "GITHUB_OUTPUT": str(output)}
        with patch.dict(os.environ, env), patch.object(subprocess, "check_output", respond):
            release.main()
        self.assertEqual(output.read_text().splitlines(),
                         [f"revision={self.first}", "version=0.4.0", "available=true"])


if __name__ == "__main__":
    unittest.main()
