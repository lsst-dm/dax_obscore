# This file is part of dax_obscore.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import os
import unittest

import yaml
from click.testing import CliRunner

from lsst.daf.butler.tests.utils import makeTestTempDir, removeTestTempDir
from lsst.dax.obscore.cli.cmd.commands import obscore as obscore_cli
from lsst.dax.obscore.config import WhereBind
from lsst.dax.obscore.script import obscore_export_caom
from lsst.dax.obscore.tests import DaxObsCoreTestMixin

try:
    import caom2
except ImportError:
    caom2 = None

TESTDIR = os.path.abspath(os.path.dirname(__file__))


@unittest.skipUnless(caom2 is not None, "caom2 is not installed")
class ExportCaomTestCase(unittest.TestCase, DaxObsCoreTestMixin):
    """Tests for obscore_export_caom."""

    def setUp(self):
        self.root = makeTestTempDir(TESTDIR)
        self.destination = os.path.join(self.root, "caom")
        # The export opens the repository read-only, which needs the
        # datastore to have been initialized by a writeable butler first.
        butler = self.make_butler(without_datastore=False)
        self.enterContext(butler)
        butler.import_(filename=os.path.join(TESTDIR, "data", "hsc_gen3.yaml"), without_datastore=True)
        self.butler = butler
        refs = butler.query_datasets(
            "_mock_calexp", collections="HSC/runs/ci_hsc", limit=None, with_dimension_records=True
        )
        # Visit observations are named after the visit.
        self.visits = {ref.dataId["visit"]: ref.dataId.records["visit"].name for ref in refs}
        self.coadds = butler.query_datasets("_mock_deepCoadd", collections="HSC/runs/ci_hsc", limit=None)
        self.tracts = {ref.dataId["tract"] for ref in self.coadds}

    def tearDown(self):
        removeTestTempDir(self.root)

    def write_config(self, config):
        """Write an exporter configuration to a file and return its path."""
        path = os.path.join(self.root, "config.yaml")
        with open(path, "w") as handle:
            yaml.safe_dump(config.model_dump(mode="json", exclude_none=True), handle)
        return path

    def export(self, config=None, where=None, collections=(), dataset_type=()):
        """Run the export and return the names of the files it wrote."""
        if config is None:
            config = self.make_caom_config()
        obscore_export_caom(
            repo=self.root,
            destination=self.destination,
            config=self.write_config(config),
            where=where,
            collections=collections,
            dataset_type=dataset_type,
        )
        return sorted(os.listdir(self.destination))

    def test_writes_one_document_per_observation(self):
        """Each visit and each tract becomes one XML document."""
        written = self.export()

        self.assertEqual(len(written), len(self.visits) + len(self.tracts))
        for name in written:
            self.assertTrue(name.endswith(".xml"), name)

    def test_dataset_type_restricts_export(self):
        """Only the requested dataset types are exported."""
        written = self.export(dataset_type=["_mock_deepCoadd"])

        self.assertEqual(written, sorted(f"coadd-{tract}.xml" for tract in self.tracts))

    def test_dataset_type_without_caom_config_rejected(self):
        """A dataset type with no caom configuration is an error."""
        with self.assertRaises(ValueError) as cm:
            self.export(dataset_type=["raw"])
        self.assertIn("raw", str(cm.exception))

    def test_config_without_caom_section_rejected(self):
        """A configuration with no caom section cannot be exported."""
        with self.assertRaises(ValueError) as cm:
            self.export(config=self.make_export_config())
        self.assertIn("caom", str(cm.exception))

    def test_where_overrides_config(self):
        """A user expression replaces the one in the configuration."""
        configured, requested = sorted(self.visits)[:2]
        config = self.make_caom_config()
        config.where = WhereBind(where=f"instrument = 'HSC' AND visit = {configured}")

        written = self.export(
            config=config, dataset_type=["_mock_calexp"], where=f"instrument = 'HSC' AND visit = {requested}"
        )

        self.assertEqual(written, [f"{self.visits[requested]}.xml"])

    def test_artifacts_are_written(self):
        """Files in the datastore appear as artifacts in the documents."""
        source = os.path.join(self.root, "ingest")
        os.makedirs(source)
        self.store_datasets(self.butler, self.coadds, source)

        written = self.export(dataset_type=["_mock_deepCoadd"])

        reader = caom2.ObservationReader()
        uris = set()
        for name in written:
            observation = reader.read(os.path.join(self.destination, name))
            for plane in observation.planes.values():
                uris.update(plane.artifacts)
        self.assertEqual(len(uris), len(self.coadds))
        for uri in uris:
            self.assertTrue(uri.startswith("cadc:TEST/HSC/runs/ci_hsc/_mock_deepCoadd/"), uri)

    def test_collections_override_config(self):
        """Collections given explicitly replace those in the configuration."""
        config = self.make_caom_config()
        config.collections = ["no/such/collection"]

        written = self.export(config=config, collections=["HSC/runs/ci_hsc"])

        self.assertEqual(len(written), len(self.visits) + len(self.tracts))

    def test_cli(self):
        """The click subcommand passes its arguments to the script."""
        runner = CliRunner()
        result = runner.invoke(
            obscore_cli,
            [
                "export-caom",
                self.root,
                self.destination,
                "--config",
                self.write_config(self.make_caom_config()),
                "--dataset-type",
                "_mock_deepCoadd",
            ],
        )
        if result.exit_code != 0:
            # Surface the exception for easier debugging.
            raise AssertionError(
                f"exit_code={result.exit_code}\noutput={result.output}\nexception={result.exception!r}"
            )
        self.assertEqual(
            sorted(os.listdir(self.destination)), sorted(f"coadd-{tract}.xml" for tract in self.tracts)
        )


if __name__ == "__main__":
    unittest.main()
