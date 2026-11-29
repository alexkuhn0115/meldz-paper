"""The numbered comparison script launches the Pigeons entry beside its peers."""

from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch
from helpers.common import ROOT


class PigeonsLayoutTests(unittest.TestCase):
    def test_launches_shared_integration_script_with_declared_seeds(self):
        workflow = runpy.run_path(str(ROOT / "scripts/07_computational_comparisons.py"))
        with patch.object(
            sys, "argv", ["07", "--part", "pigeons", "--objects", "02896"]
        ), patch("helpers.common.read_spectrum", return_value=None), patch(
            "subprocess.run"
        ) as launch:
            workflow["main"]()
        self.assertEqual(launch.call_count, 3)
        for call, seed in zip(launch.call_args_list, [101, 202, 303]):
            command = call.args[0]
            self.assertEqual(
                command[1], f'--project={ROOT / "helpers/integration/julia"}'
            )
            self.assertEqual(command[2], str(ROOT / "helpers/integration/pigeons.jl"))
            self.assertEqual(command[-2:], [str(seed), "10"])
        self.assertTrue((ROOT / "helpers/integration/pigeons_bridge.jl").is_file())


if __name__ == "__main__":
    unittest.main()
