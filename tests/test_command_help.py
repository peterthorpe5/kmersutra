"""Exercise the parsers behind every installed command without any network access."""

from contextlib import redirect_stdout
from importlib import import_module
from io import StringIO
from pathlib import Path
from unittest import TestCase, mock

from tests.test_cli_compatibility_v051 import read_project_scripts


class CommandHelpTests(TestCase):
    """Ensure that installed commands start and advertise their options."""

    def test_all_commands_support_help(self) -> None:
        """Check the actual entry points, including aliases and subcommands."""
        project = Path(__file__).resolve().parents[1] / "pyproject.toml"
        for name, target in read_project_scripts(project).items():
            module, function = target.split(":")
            with self.subTest(command=name), mock.patch("sys.argv", [name, "--help"]):
                output = StringIO()
                with redirect_stdout(output), self.assertRaises(SystemExit) as result:
                    getattr(import_module(module), function)()
                self.assertEqual(result.exception.code, 0)
                self.assertIn("usage:", output.getvalue().lower())
                self.assertIn("--help", output.getvalue())
