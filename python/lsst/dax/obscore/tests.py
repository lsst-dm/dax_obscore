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

from __future__ import annotations

__all__ = ["DaxObsCoreTestMixin"]

import os
from collections.abc import Iterable

from lsst.daf.butler import Butler, Config, DatasetRef, FileDataset
from lsst.daf.butler.registry.obscore import DatasetTypeConfig
from lsst.dax.obscore import ExporterConfig
from lsst.dax.obscore.caom_config import CaomConfig


class DaxObsCoreTestMixin:
    """Shared code for ObsCore tests involving a butler."""

    root: str
    """Location of Butler root. Created in setUp."""

    def make_butler(self, without_datastore: bool = True) -> Butler:
        """Return new Butler instance on each call.

        Parameters
        ----------
        without_datastore : `bool`, optional
            If `True` the butler has a registry but no datastore. If `False`
            it has a file datastore rooted at ``root``.

        Returns
        -------
        butler : `~lsst.daf.butler.Butler`
            Writeable butler for a new repository.
        """
        config = Config()
        config["root"] = self.root
        config["registry", "db"] = f"sqlite:///{self.root}/gen3.sqlite3"
        butler = Butler.from_config(
            Butler.makeRepo(self.root, config=config), writeable=True, without_datastore=without_datastore
        )
        return butler

    def store_datasets(
        self,
        butler: Butler,
        refs: Iterable[DatasetRef],
        source_dir: str,
        transfer: str = "copy",
        record_size: bool = True,
    ) -> None:
        """Ingest a small file into the datastore for each dataset.

        Parameters
        ----------
        butler : `~lsst.daf.butler.Butler`
            Butler with a datastore. The datasets must already exist in its
            registry.
        refs : `~collections.abc.Iterable` [ `~lsst.daf.butler.DatasetRef` ]
            Datasets to store. Each gets a file named after its dataset ID.
        source_dir : `str`
            Directory in which to create the files before they are ingested.
            It must be outside the butler root.
        transfer : `str`, optional
            Ingest transfer mode. ``copy`` places the file inside the
            datastore, which then records a path relative to its root.
            ``direct`` leaves the file in ``source_dir``, and the datastore
            records its absolute URI.
        record_size : `bool`, optional
            If `False` the datastore does not record the size of the files.
        """
        datasets = []
        for ref in refs:
            path = os.path.join(source_dir, f"{ref.id}.yaml")
            with open(path, "w") as handle:
                handle.write("a: 1\n")
            datasets.append(
                FileDataset(path=path, refs=[ref], formatter="lsst.daf.butler.formatters.yaml.YamlFormatter")
            )
        butler.ingest(*datasets, transfer=transfer, record_validation_info=record_size)

    def make_export_config(self) -> ExporterConfig:
        """Prepare configuration for exporter."""
        config = ExporterConfig(
            version=0,
            facility_name="Subaru",
            obs_collection="obs-collection",
            obs_publisher_did_fmt="ivo://org.rubinobs/usdac/lsst-dp1?repo=dp1&id={id}",
            collections=["HSC/runs/ci_hsc"],
            use_butler_uri=False,
            dataset_types={
                "raw": DatasetTypeConfig(
                    calib_level=1,
                    dataproduct_type="image",
                    dataproduct_subtype="lsst.raw",
                    obs_id_fmt="{records[exposure].obs_id}",
                    datalink_url_fmt="http://datalink.org/{obs_id}",
                ),
                "_mock_calexp": DatasetTypeConfig(
                    calib_level=2,
                    dataproduct_type="image",
                    dataproduct_subtype="lsst.calexp",
                    obs_id_fmt="{records[visit].name}",
                    datalink_url_fmt="http://datalink.org/{obs_id}",
                ),
                "_mock_deepCoadd": DatasetTypeConfig(
                    calib_level=3,
                    dataproduct_type="image",
                    dataproduct_subtype="lsst.deepCoadd",
                    obs_id_fmt="{skymap}-{tract}-{patch}",
                    datalink_url_fmt="http://datalink.org/{id}",
                ),
            },
            spectral_ranges={
                "r": [552.0e-9, 691.0e-9],
                "i": [691.0e-9, 818.0e-9],
                "HSC-R": [543.0e-9, 693.0e-9],
                "HSC-I": [690.0e-9, 842.0e-9],
            },
            extra_columns={
                "day_obs": {"template": "{records[visit].day_obs}", "type": "int", "doc": "Some docstring"}
            },
            origin={
                "publisher": "Publisher",
                "citation": "10.rubin/dataset",
                "article": "10.rubin/article",
                "publication_date": "2025-06-30",
            },
        )
        return config

    def make_caom_config(self) -> ExporterConfig:
        """Return an exporter configuration with a CAOM block.

        Returns
        -------
        config : `ExporterConfig`
            Configuration covering the mock dataset types, extended with
            CAOM settings.
        """
        config = self.make_export_config()
        config.caom = CaomConfig.model_validate(
            {
                "telescope_name": "Subaru Telescope",
                "proposal_id": "TEST-PROPOSAL",
                "em_band": "OPTICAL",
                "provenance": {"name": "LSST Science Pipelines", "version": "v29.0"},
                "read_groups": ["ivo://example.org/gms?TEST"],
                "content_type": "application/fits",
                "artifact_uri_fmt": "cadc:TEST/{datastore_path}",
                "dataset_types": {
                    "_mock_calexp": {
                        "observation_id_fmt": "{records[visit].name}",
                        "product_id_fmt": "calexp-{detector}",
                        "s_pixel_scale": 0.17,
                        "auxiliary_datasets": {"_mock_calexp_background": "auxiliary"},
                    },
                    "_mock_deepCoadd": {
                        "observation_id_fmt": "coadd-{tract}",
                        "product_id_fmt": "deepCoadd-{patch}-{band}",
                        "derived": True,
                        "algorithm": "mock.coadd",
                        "s_pixel_scale": 0.17,
                    },
                },
            }
        )
        return config
