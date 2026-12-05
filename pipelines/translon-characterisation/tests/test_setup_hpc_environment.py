import json
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).parents[1] / 'bin' / 'setup_hpc_environment.py'
REPO = Path(__file__).parents[3]


def load_setup_module():
    spec = importlib.util.spec_from_file_location('setup_hpc_environment', SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class HpcSetupTest(unittest.TestCase):
    def test_setup_is_idempotent_and_writes_explicit_config(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'translon'
            result = subprocess.run([
                sys.executable, str(SCRIPT), '--root', str(root), '--repo', str(REPO),
                '--partition', 'standard', '--account', 'project-a', '--skip-runtime-check',
            ], check=True, capture_output=True, text=True)
            self.assertIn('Prepared', result.stdout)
            for name in ('apptainer-cache', 'tmp', 'work', 'logs', 'results', 'inputs', 'references', 'models'):
                self.assertTrue((root / name).is_dir(), name)
            config = (root / 'hpc.config').read_text()
            self.assertIn("queue = 'standard'", config)
            self.assertIn("clusterOptions = '--account=project-a'", config)
            self.assertIn("cacheDir = '/", config)
            self.assertFalse((root / 'hpc.env').exists())
            self.assertFalse((root / 'run_characterisation.sh').exists())
            report = json.loads((root / 'setup-report.json').read_text())
            self.assertEqual(report['profile'], 'apptainer_slurm')
            self.assertEqual(report['config'], str((root / 'hpc.config').resolve()))

            second = subprocess.run([
                sys.executable, str(SCRIPT), '--root', str(root), '--repo', str(REPO),
                '--skip-runtime-check',
            ], check=True, capture_output=True, text=True)
            self.assertIn('Prepared', second.stdout)

    def test_required_input_manifest_is_checked(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'translon'
            manifest = Path(tmp) / 'inputs.tsv'
            manifest.write_text('name\tpath\trequired\nintervals\t' + str(Path(tmp) / 'missing.bed') + '\tyes\n')
            result = subprocess.run([
                sys.executable, str(SCRIPT), '--root', str(root), '--repo', str(REPO),
                '--inputs-manifest', str(manifest), '--skip-runtime-check',
            ], capture_output=True, text=True)
            self.assertEqual(result.returncode, 2)
            self.assertIn('required input is missing', result.stderr)

    def test_singularity_config_is_explicit(self):
        module = load_setup_module()
        config = module.hpc_config_text(Path('/tmp/translon'), 'local', None, None, 'singularity')
        self.assertIn('singularity {', config)
        self.assertIn("enabled = true", config)
        self.assertIn('apptainer.enabled = false', config)
        self.assertNotIn('apptainer {', config)


if __name__ == '__main__':
    unittest.main()
