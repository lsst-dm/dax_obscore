# This file is part of dax_obscore.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (http://www.lsst.org).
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
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

import os
import unittest
from unittest import mock

import astropy.units as u

from lsst.daf.butler.datastore.record_data import DatastoreRecordData
from lsst.daf.butler.datastore.stored_file_info import StoredFileInfo
from lsst.daf.butler.tests.utils import makeTestTempDir, removeTestTempDir
from lsst.dax.obscore.caom_config import CaomConfig
from lsst.dax.obscore.caom_exporter import CaomExporter
from lsst.dax.obscore.config import WhereBind
from lsst.dax.obscore.tests import DaxObsCoreTestMixin
from lsst.resources import ResourcePath

try:
    import caom2
except ImportError:
    caom2 = None

TESTDIR = os.path.abspath(os.path.dirname(__file__))


class _NotADatastore:
    """File transfer source that is not the butler's own datastore, as a
    remote butler has.

    Parameters
    ----------
    datastore : `lsst.daf.butler.Datastore`
        Datastore that answers the requests.
    """

    name = "not-a-datastore"

    def __init__(self, datastore):
        self._datastore = datastore

    def get_file_info_for_transfer(self, dataset_ids):
        return self._datastore.get_file_info_for_transfer(dataset_ids)


@unittest.skipUnless(caom2 is not None, "caom2 is not installed")
class CaomExporterTestCase(unittest.TestCase, DaxObsCoreTestMixin):
    """Tests of CaomExporter."""

    def setUp(self):
        self.root = makeTestTempDir(TESTDIR)
        # Somewhere outside the butler root to create files for ingest.
        self.external = makeTestTempDir(TESTDIR)

    def tearDown(self):
        removeTestTempDir(self.external)
        removeTestTempDir(self.root)

    def make_populated_butler(self, without_datastore=True):
        """Return a butler with the test data imported into its registry."""
        butler = self.make_butler(without_datastore=without_datastore)
        self.enterContext(butler)
        butler.import_(filename=os.path.join(TESTDIR, "data", "hsc_gen3.yaml"), without_datastore=True)
        return butler

    def get_refs(self, butler, dataset_type):
        """Return every dataset of one type, in a repeatable order."""
        return sorted(butler.query_datasets(dataset_type, collections="HSC/runs/ci_hsc", limit=None))

    def make_stored_butler(self, *dataset_types):
        """Return a butler holding a datastore file for every dataset of the
        given types.
        """
        butler = self.make_populated_butler(without_datastore=False)
        for dataset_type in dataset_types:
            self.store_datasets(butler, self.get_refs(butler, dataset_type), self.external)
        return butler

    def with_rewrites(self, config, *rules):
        """Add ``(prefix, replacement)`` path rewrite rules to a config."""
        config.caom = CaomConfig.model_validate(
            config.caom.model_dump()
            | {"artifact_path_rewrites": [{"prefix": p, "replacement": r} for p, r in rules]}
        )
        return config

    def import_file_records(self, butler, ref, files):
        """Register file records for one dataset directly with the
        datastore, without any file having to exist.

        ``files`` holds a ``(path, component, file_size)`` tuple for each
        record.
        """
        datastore = butler._datastore
        (table_name,) = datastore.get_opaque_table_definitions()
        infos = [
            StoredFileInfo(
                formatter="lsst.daf.butler.formatters.yaml.YamlFormatter",
                path=path,
                storageClass=ref.datasetType.storageClass,
                component=component,
                checksum=None,
                file_size=file_size,
            )
            for path, component, file_size in files
        ]
        datastore.import_records({datastore.name: DatastoreRecordData(records={ref.id: {table_name: infos}})})

    def store_component_files(self, butler, ref):
        """Record an image and a mask file for one dataset.

        The datastore only writes a dataset as several files for a
        composite storage class, so the records are registered directly.
        """
        self.import_file_records(
            butler,
            ref,
            [(f"components/{ref.id}_{component}.yaml", component, 5) for component in ("image", "mask")],
        )

    def artifacts(self, observations):
        """Return every artifact in the observations."""
        return [
            artifact
            for observation in observations
            for plane in observation.planes.values()
            for artifact in plane.artifacts.values()
        ]

    def artifact_uris(self, observations):
        """Return the URI of every artifact in the observations."""
        return [artifact.uri for artifact in self.artifacts(observations)]

    def make_single_type_config(self, dataset_type):
        """Return a CAOM config restricted to one dataset type."""
        config = self.make_caom_config()
        config.select_dataset_types([dataset_type])
        config.caom.dataset_types = {dataset_type: config.caom.dataset_types[dataset_type]}
        return config

    def test_calexp_observations(self):
        """Visit-based records group into one Observation per visit."""
        butler = self.make_stored_butler("_mock_calexp", "_mock_calexp_background")
        config = self.make_single_type_config("_mock_calexp")

        observations = list(CaomExporter(butler, config).iter_observations())

        self.assertGreater(len(observations), 0)
        for observation in observations:
            self.assertIsInstance(observation, caom2.SimpleObservation)
            self.assertEqual(observation.collection, "obs-collection")
            self.assertEqual(observation.telescope.name, "Subaru Telescope")
            self.assertEqual(observation.proposal.id, "TEST-PROPOSAL")
            self.assertEqual(observation.type, "science")
            self.assertEqual(observation.intent, caom2.ObservationIntentType.SCIENCE)
            self.assertGreater(len(observation.planes), 0)
            for plane in observation.planes.values():
                self.assertEqual(plane.calibration_level, caom2.CalibrationLevel.CALIBRATED)
                self.assertEqual(plane.data_product_type, caom2.DataProductType.IMAGE)
                self.assertEqual(plane.provenance.name, "LSST Science Pipelines")
                self.assertEqual(plane.provenance.version, "v29.0")
                self.assertIsNotNone(plane.provenance.run_id)
                self.assertIsNotNone(plane.position)
                self.assertIsInstance(plane.position.bounds, caom2.shape.Polygon)
                self.assertIsNotNone(plane.energy)
                self.assertIn(caom2.EnergyBand.OPTICAL, plane.energy.energy_bands)
                self.assertIsNotNone(plane.time)
                self.assertGreaterEqual(len(plane.artifacts), 1)
                primary = [
                    artifact
                    for artifact in plane.artifacts.values()
                    if artifact.product_type == caom2.ProductType.THIS
                ]
                self.assertEqual(len(primary), 1)
                for artifact in plane.artifacts.values():
                    self.assertEqual(artifact.content_type, "application/fits")
                    self.assertEqual(artifact.release_type, caom2.ReleaseType.DATA)
                self.assertTrue(primary[0].uri.startswith("cadc:TEST/HSC/runs/ci_hsc/_mock_calexp/"))

    def test_coadd_is_derived(self):
        """Coadd records produce DerivedObservations keyed on tract."""
        butler = self.make_populated_butler()
        config = self.make_single_type_config("_mock_deepCoadd")

        observations = list(CaomExporter(butler, config).iter_observations())

        self.assertGreater(len(observations), 0)
        for observation in observations:
            self.assertIsInstance(observation, caom2.DerivedObservation)
            self.assertEqual(observation.algorithm.name, "mock.coadd")
            self.assertTrue(observation.observation_id.startswith("coadd-"))
            for plane in observation.planes.values():
                self.assertEqual(plane.calibration_level, caom2.CalibrationLevel.PRODUCT)
                self.assertTrue(plane.product_id.startswith("deepCoadd-"))

    def test_pixel_scale_becomes_sample_size(self):
        """The configured pixel scale reaches Position.sampleSize in deg."""
        butler = self.make_populated_butler()
        config = self.make_single_type_config("_mock_calexp")

        observations = list(CaomExporter(butler, config).iter_observations())
        plane = next(iter(observations[0].planes.values()))

        self.assertAlmostEqual(plane.position.sample_size, (0.17 * u.arcsec).to_value(u.deg), places=12)

    def test_illegal_observation_id_sanitized(self):
        """An identifier illegal in a URI is sanitized, with a warning."""
        butler = self.make_populated_butler()
        config = self.make_single_type_config("_mock_deepCoadd")
        # The test skymap is named "discrete/ci_hsc", so this template
        # expands to an identifier containing a slash.
        config.caom.dataset_types["_mock_deepCoadd"].observation_id_fmt = "{skymap}-{tract}"

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING") as logs:
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertGreater(len(observations), 0)
        for observation in observations:
            self.assertTrue(observation.observation_id.startswith("discrete_ci_hsc-"))
        # The substitution is reported once per distinct identifier rather
        # than once per record, so there are fewer warnings than planes.
        substitution_warnings = [line for line in logs.output if "observation_id_fmt" in line]
        self.assertEqual(len(substitution_warnings), len(observations))
        total_planes = sum(len(observation.planes) for observation in observations)
        self.assertGreater(total_planes, len(substitution_warnings))

    def test_sanitized_identifier_collision_detected(self):
        """Two identifiers collapsing onto one abort rather than merge."""
        butler = self.make_populated_butler()
        config = self.make_caom_config()
        # These differ only in a character that sanitization removes, so
        # both become "shared_observation".
        config.caom.dataset_types["_mock_calexp"].observation_id_fmt = "shared/observation"
        config.caom.dataset_types["_mock_deepCoadd"].observation_id_fmt = "shared_observation"

        with self.assertRaises(ValueError) as cm:
            list(CaomExporter(butler, config).iter_observations())
        message = str(cm.exception)
        self.assertIn("shared_observation", message)
        self.assertIn("merge unrelated records", message)

    def test_product_id_collision_is_scoped_to_observation(self):
        """The same product ID in different observations is not a collision."""
        butler = self.make_populated_butler()
        config = self.make_single_type_config("_mock_calexp")
        # Every visit has a detector 23 plane, so this product ID recurs
        # across observations and must not be treated as a collision.
        observations = list(CaomExporter(butler, config).iter_observations())

        self.assertGreater(len(observations), 1)
        repeated = [o for o in observations if "calexp-23" in o.planes]
        self.assertGreater(len(repeated), 1)

    def test_merges_across_dataset_types(self):
        """Two dataset types sharing an observation ID share an Observation."""
        butler = self.make_populated_butler()
        config = self.make_caom_config()
        # Give the coadd the same observation ID template as the calexp so
        # that the two dataset types collide deliberately.
        config.caom.dataset_types["_mock_deepCoadd"].observation_id_fmt = "shared-observation"
        config.caom.dataset_types["_mock_calexp"].observation_id_fmt = "shared-observation"

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING"):
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual(len(observations), 1)
        product_ids = set(observations[0].planes)
        self.assertTrue(any(p.startswith("calexp-") for p in product_ids))
        self.assertTrue(any(p.startswith("deepCoadd-") for p in product_ids))
        levels = {plane.calibration_level for plane in observations[0].planes.values()}
        self.assertEqual(levels, {caom2.CalibrationLevel.CALIBRATED, caom2.CalibrationLevel.PRODUCT})

    def make_shared_derived_config(self, calexp_algorithm):
        """Return a config in which both dataset types are derived and
        share one Observation.
        """
        config = self.make_caom_config()
        calexp = config.caom.dataset_types["_mock_calexp"]
        calexp.derived = True
        calexp.algorithm = calexp_algorithm
        calexp.observation_id_fmt = "shared-observation"
        config.caom.dataset_types["_mock_deepCoadd"].observation_id_fmt = "shared-observation"
        return config

    def test_conflicting_algorithms_are_reported(self):
        """Dataset types sharing an Observation but naming different
        algorithms are reported once, and the first algorithm is kept.
        """
        butler = self.make_populated_butler()
        config = self.make_shared_derived_config("mock.other")

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING") as logs:
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual(len(observations), 1)
        # The calexp is processed first, so its algorithm is the one kept.
        self.assertEqual(observations[0].algorithm.name, "mock.other")
        reports = [line for line in logs.output if "mock.coadd" in line and "mock.other" in line]
        self.assertEqual(len(reports), 1, logs.output)
        self.assertIn("_mock_deepCoadd", reports[0])

    def test_matching_algorithms_are_not_reported(self):
        """Dataset types sharing an Observation and an algorithm merge
        without comment on the algorithm.
        """
        butler = self.make_populated_butler()
        config = self.make_shared_derived_config("mock.coadd")

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING") as logs:
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual(len(observations), 1)
        self.assertEqual(observations[0].algorithm.name, "mock.coadd")
        self.assertEqual([line for line in logs.output if "algorithm" in line], [])

    def test_duplicate_product_id_is_an_error(self):
        """Colliding product IDs from different dataset types abort."""
        butler = self.make_populated_butler()
        config = self.make_caom_config()
        config.caom.dataset_types["_mock_deepCoadd"].observation_id_fmt = "shared-observation"
        config.caom.dataset_types["_mock_calexp"].observation_id_fmt = "shared-observation"
        config.caom.dataset_types["_mock_deepCoadd"].product_id_fmt = "collide"
        config.caom.dataset_types["_mock_calexp"].product_id_fmt = "collide"

        with self.assertRaises(ValueError) as cm:
            list(CaomExporter(butler, config).iter_observations())
        self.assertIn("collide", str(cm.exception))

    def test_artifact_uri_uses_datastore_path(self):
        """{datastore_path} is the file's path relative to the datastore."""
        butler = self.make_stored_butler("_mock_calexp")
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}

        observations = list(CaomExporter(butler, config).iter_observations())

        root = ResourcePath(self.root, forceDirectory=True)
        expected = {
            f"cadc:TEST/{butler.getURI(ref).relative_to(root)}"
            for ref in self.get_refs(butler, "_mock_calexp")
        }
        self.assertEqual(set(self.artifact_uris(observations)), expected)
        for observation in observations:
            for plane in observation.planes.values():
                self.assertEqual(len(plane.artifacts), 1)

    def test_dataset_without_file_has_no_artifact(self):
        """A dataset the datastore holds no file for gets no artifact."""
        butler = self.make_populated_butler(without_datastore=False)
        refs = self.get_refs(butler, "_mock_calexp")
        self.store_datasets(butler, refs[:1], self.external)
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING") as logs:
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual(sum(len(observation.planes) for observation in observations), len(refs))
        self.assertEqual(len(self.artifact_uris(observations)), 1)
        # The planes left without an artifact are counted in one warning.
        self.assertTrue(any(f"{len(refs) - 1} of {len(refs)}" in line for line in logs.output), logs.output)

    def test_no_datastore_exports_no_artifacts(self):
        """A butler without a datastore still exports, without artifacts."""
        butler = self.make_populated_butler()
        config = self.make_single_type_config("_mock_calexp")

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING"):
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertGreater(len(observations), 0)
        self.assertEqual(self.artifact_uris(observations), [])

    def test_zip_member_keeps_fragment(self):
        """A file inside a zip is identified by the zip path and a fragment."""
        butler = self.make_stored_butler("_mock_calexp")
        refs = self.get_refs(butler, "_mock_calexp")
        zip_uri = butler.retrieve_artifacts_zip(refs, destination=self.external)
        butler.pruneDatasets(refs, unstore=True, disassociate=False, purge=False)
        butler.ingest_zip(zip_uri, transfer="copy")
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}

        observations = list(CaomExporter(butler, config).iter_observations())

        uris = self.artifact_uris(observations)
        self.assertEqual(len(uris), len(refs))
        zip_paths = {uri.partition("#")[0] for uri in uris}
        self.assertEqual(len(zip_paths), 1)
        self.assertRegex(zip_paths.pop(), r"^cadc:TEST/zips/.+\.zip$")
        self.assertEqual(
            {uri.partition("#")[2] for uri in uris}, {butler.getURI(ref).fragment for ref in refs}
        )
        # The fragment must survive schema validation when written.
        count = CaomExporter(butler, config).to_directory(os.path.join(self.root, "caom"))
        self.assertEqual(count, len(observations))

    def test_external_file_without_rule_aborts(self):
        """A file outside the datastore needs a rewrite rule to be exported."""
        butler = self.make_populated_butler(without_datastore=False)
        refs = self.get_refs(butler, "_mock_calexp")
        self.store_datasets(butler, refs[:1], self.external, transfer="direct")
        config = self.make_single_type_config("_mock_calexp")

        with self.assertRaises(ValueError) as cm:
            list(CaomExporter(butler, config).iter_observations())
        message = str(cm.exception)
        self.assertIn("artifact_path_rewrites", message)
        self.assertIn(f"{refs[0].id}.yaml", message)

    def test_external_file_rewritten_by_first_matching_rule(self):
        """The first rule whose prefix matches an external file is applied."""
        butler = self.make_populated_butler(without_datastore=False)
        refs = self.get_refs(butler, "_mock_calexp")
        self.store_datasets(butler, refs[:1], self.external, transfer="direct")
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}
        external = ResourcePath(self.external, forceDirectory=True).geturl()
        # Both prefixes match, so the order decides the result.
        config = self.with_rewrites(config, (external, "raw/"), ("file://", "wrong/"))

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING"):
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual(self.artifact_uris(observations), [f"cadc:TEST/raw/{refs[0].id}.yaml"])

    def test_rewrite_rules_ignore_files_inside_datastore(self):
        """Rewrite rules never alter a path relative to the datastore root."""
        butler = self.make_stored_butler("_mock_calexp")
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}
        config = self.with_rewrites(config, ("HSC/", "rewritten/"))

        observations = list(CaomExporter(butler, config).iter_observations())

        uris = self.artifact_uris(observations)
        self.assertGreater(len(uris), 0)
        for uri in uris:
            self.assertTrue(uri.startswith("cadc:TEST/HSC/runs/ci_hsc/"), uri)

    def test_unset_template_uses_butler_uri(self):
        """Without a template the artifact URI is the absolute Butler URI."""
        butler = self.make_populated_butler(without_datastore=False)
        refs = self.get_refs(butler, "_mock_calexp")
        self.store_datasets(butler, refs[:1], self.external)
        self.store_datasets(butler, refs[1:2], self.external, transfer="direct")
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}
        config.caom.artifact_uri_fmt = None

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING"):
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual(set(self.artifact_uris(observations)), {str(butler.getURI(ref)) for ref in refs[:2]})

    def test_butler_uri_keyword(self):
        """{butler_uri} expands to the absolute Butler URI of the file."""
        butler = self.make_populated_butler(without_datastore=False)
        refs = self.get_refs(butler, "_mock_calexp")
        # A file outside the datastore root needs no rewrite rule, because
        # this template does not ask for its datastore path.
        self.store_datasets(butler, refs[:1], self.external, transfer="direct")
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}
        config.caom.artifact_uri_fmt = "{butler_uri}?id={id}"

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING"):
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual(self.artifact_uris(observations), [f"{butler.getURI(refs[0])}?id={refs[0].id}"])

    def test_multiple_files_give_one_artifact_each(self):
        """A dataset stored as several files gets an artifact per file."""
        butler = self.make_populated_butler(without_datastore=False)
        ref = self.get_refs(butler, "_mock_calexp")[0]
        self.store_component_files(butler, ref)
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING"):
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual(
            set(self.artifact_uris(observations)),
            {f"cadc:TEST/components/{ref.id}_image.yaml", f"cadc:TEST/components/{ref.id}_mask.yaml"},
        )
        planes = [plane for observation in observations for plane in observation.planes.values()]
        self.assertEqual(max(len(plane.artifacts) for plane in planes), 2)

    def test_files_sharing_a_uri_abort(self):
        """Several files of one dataset must not collapse onto one URI."""
        butler = self.make_populated_butler(without_datastore=False)
        ref = self.get_refs(butler, "_mock_calexp")[0]
        self.store_component_files(butler, ref)
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}
        # Nothing in this template distinguishes one file from another.
        config.caom.artifact_uri_fmt = "cadc:TEST/{dataset_type}/{id}"

        with self.assertRaises(ValueError) as cm:
            list(CaomExporter(butler, config).iter_observations())
        self.assertIn(str(ref.id), str(cm.exception))
        self.assertIn("datastore_path", str(cm.exception))

    def test_datastore_path_needs_the_datastore_itself(self):
        """{datastore_path} is refused when paths do not come directly from
        the datastore.
        """
        butler = self.make_stored_butler("_mock_calexp")
        config = self.make_single_type_config("_mock_calexp")
        source = _NotADatastore(butler._datastore)

        with mock.patch.object(
            type(butler), "_file_transfer_source", new_callable=mock.PropertyMock, return_value=source
        ):
            with self.assertRaises(ValueError) as cm:
                CaomExporter(butler, config)
        self.assertIn("datastore_path", str(cm.exception))

    def test_butler_uri_does_not_need_the_datastore_itself(self):
        """A template without {datastore_path} works with any source of
        file locations.
        """
        butler = self.make_stored_butler("_mock_calexp")
        refs = self.get_refs(butler, "_mock_calexp")
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}
        config.caom.artifact_uri_fmt = "{butler_uri}"
        source = _NotADatastore(butler._datastore)

        with mock.patch.object(
            type(butler), "_file_transfer_source", new_callable=mock.PropertyMock, return_value=source
        ):
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual(set(self.artifact_uris(observations)), {str(butler.getURI(ref)) for ref in refs})

    def test_only_exported_auxiliary_datasets_are_looked_up(self):
        """Auxiliary datasets of planes that are not exported are ignored."""
        butler = self.make_stored_butler("_mock_calexp")
        refs = self.get_refs(butler, "_mock_calexp_background")
        visit = refs[0].dataId["visit"]
        # Only the visit being exported has files for its auxiliary datasets.
        self.store_datasets(butler, [ref for ref in refs if ref.dataId["visit"] == visit], self.external)
        config = self.make_single_type_config("_mock_calexp")
        config.where = WhereBind(where=f"instrument = 'HSC' AND visit = {visit}")

        # Every exported dataset has a file, so nothing is reported missing.
        with self.assertNoLogs("lsst.dax.obscore.caom_exporter", level="WARNING"):
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual(len(observations), 1)
        for plane in observations[0].planes.values():
            self.assertEqual(len(plane.artifacts), 2)

    def test_content_length_is_recorded_size(self):
        """Artifact.contentLength is the size the datastore records."""
        butler = self.make_populated_butler(without_datastore=False)
        ref = self.get_refs(butler, "_mock_calexp")[0]
        # No file exists at this path, so the size can only have come from
        # the record.
        self.import_file_records(butler, ref, [(f"sized/{ref.id}.yaml", None, 12345)])
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING"):
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual([artifact.content_length for artifact in self.artifacts(observations)], [12345])

    def test_content_length_read_from_file_when_not_recorded(self):
        """A size missing from the datastore record is read from the file."""
        butler = self.make_populated_butler(without_datastore=False)
        ref = self.get_refs(butler, "_mock_calexp")[0]
        self.store_datasets(butler, [ref], self.external, record_size=False)
        (stored,) = butler._datastore.getStoredItemsInfo(ref)
        self.assertLess(stored.file_size, 0)
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING"):
            observations = list(CaomExporter(butler, config).iter_observations())

        self.assertEqual(
            [artifact.content_length for artifact in self.artifacts(observations)],
            [butler.getURI(ref).size()],
        )

    def test_content_length_unset_for_unsized_zip_member(self):
        """A zip member with no recorded size has no contentLength, because
        only the size of the whole archive can be read.
        """
        butler = self.make_populated_butler(without_datastore=False)
        ref = self.get_refs(butler, "_mock_calexp")[0]
        self.import_file_records(butler, ref, [("zips/ab/archive.zip#zip-path=member.yaml", None, -1)])
        config = self.make_single_type_config("_mock_calexp")
        config.caom.dataset_types["_mock_calexp"].auxiliary_datasets = {}

        with self.assertLogs("lsst.dax.obscore.caom_exporter", level="WARNING"):
            observations = list(CaomExporter(butler, config).iter_observations())

        (artifact,) = self.artifacts(observations)
        self.assertEqual(artifact.uri, "cadc:TEST/zips/ab/archive.zip#zip-path=member.yaml")
        self.assertIsNone(artifact.content_length)

    def test_to_directory_writes_valid_xml(self):
        """Documents are written per Observation and validate against XSD."""
        butler = self.make_stored_butler("_mock_calexp", "_mock_calexp_background", "_mock_deepCoadd")
        config = self.make_caom_config()
        destination = os.path.join(self.root, "caom")

        count = CaomExporter(butler, config).to_directory(destination)

        self.assertGreater(count, 0)
        written = sorted(os.listdir(destination))
        self.assertEqual(len(written), count)
        for name in written:
            self.assertTrue(name.endswith(".xml"))
            with open(os.path.join(destination, name), "rb") as handle:
                head = handle.read(512)
            self.assertIn(b"Observation", head)

    def test_auxiliary_artifacts(self):
        """Auxiliary dataset types add artifacts to the matching plane."""
        butler = self.make_stored_butler("_mock_calexp", "_mock_calexp_background")
        config = self.make_single_type_config("_mock_calexp")

        observations = list(CaomExporter(butler, config).iter_observations())

        plane = next(iter(observations[0].planes.values()))
        product_types = {artifact.product_type for artifact in plane.artifacts.values()}
        self.assertIn(caom2.ProductType.THIS, product_types)
        self.assertIn(caom2.ProductType.AUXILIARY, product_types)
        uris = {artifact.uri for artifact in plane.artifacts.values()}
        self.assertTrue(any("_mock_calexp_background" in uri for uri in uris))


if __name__ == "__main__":
    unittest.main()
