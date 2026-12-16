.. _lsst.dax.obscore-caom-export:

###########
CAOM export
###########

``butler obscore export-caom`` exports Butler datasets as `Common Archive Observation Model <https://www.opencadc.org/caom2/>`_ (CAOM) observations, writing one XML document per observation.

The command reads registry records, datastore records and configuration.
It never opens a data file, and asks the file store for the size of a file only when the datastore has not recorded it.
Every value it writes is taken from the ObsCore record that ``butler obscore export`` would produce for the same dataset, from the datastore's record of where the file is stored, or from the ``caom`` section of the same configuration file.
Building both exports from one set of records is deliberate: it prevents the CAOM description of a dataset from drifting away from the ObsCore description of it.

Running the command
===================

.. code-block:: bash

   butler obscore export-caom /repo/dp1 caom-output -c configs/dp1.yaml

``DESTINATION`` is a directory rather than a file, and is created if it does not exist.
Each observation is written to ``<observation_id>.xml`` within it, with characters that are awkward in a file name replaced by underscores.

The ``--dataset-type``, ``--collections`` and ``--where`` options behave as they do for ``butler obscore export``, so both commands accept the same configuration file and the same filters.
``--dataset-type`` selects among the dataset types configured in the ``caom`` section, and reports an error if given a dataset type that has no CAOM configuration.

Installation
============

The command needs the ``caom2`` package, which is an optional dependency:

.. code-block:: bash

   pip install lsst-dax-obscore[caom]

Nothing else in ``dax_obscore`` imports ``caom2``, so an installation without it is fully functional for every other command.
Attempting to run ``export-caom`` without it raises an error naming the extra.

Configuration
=============

CAOM settings live in a ``caom`` section of the ordinary ObsCore configuration file.
Only dataset types listed under ``caom.dataset_types`` are exported, and each must also appear in the top-level ``dataset_types``.

.. code-block:: yaml

   caom:
     telescope_name: "8.4-meter Simonyi Survey Telescope"
     proposal_id: LSST
     em_band: OPTICAL
     provenance:
       name: "LSST Science Pipelines"
       version: "v29.0"
       project: DRP
     read_groups:
       - "ivo://cadc.nrc.ca/gms?LSST_CADC"
     intent: science
     observation_type: science
     content_type: application/fits
     artifact_uri_fmt: "lsst:dp1/{datastore_path}"
     dataset_types:
       visit_image:
         observation_id_fmt: "{records[visit].name}"
         product_id_fmt: "visit_image-{records[detector].full_name}"
         s_pixel_scale: 0.2
       deep_coadd:
         observation_id_fmt: "{skymap}-{tract}"
         product_id_fmt: "deep_coadd-{patch}-{band}"
         derived: true
         algorithm: "lsst.coadd"
         s_pixel_scale: 0.2
         auxiliary_datasets:
           deep_coadd_n_image: auxiliary

The attributes are documented on :py:class:`~lsst.dax.obscore.caom_config.CaomConfig`, :py:class:`~lsst.dax.obscore.caom_config.CaomDatasetTypeConfig`, :py:class:`~lsst.dax.obscore.caom_config.CaomProvenanceConfig` and :py:class:`~lsst.dax.obscore.caom_config.CaomPathRewrite`.

Values derived from the ObsCore configuration
---------------------------------------------

Anything the ObsCore configuration already states is derived rather than repeated.

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - CAOM element
     - Source
   * - ``Observation.collection``
     - ``obs_collection``
   * - ``Observation.instrument``
     - record ``instrument_name``, which honors ``fallback_instrument``
   * - ``Observation.target``
     - record ``target_name``
   * - ``Observation.metaRelease``
     - ``origin.publication_date``
   * - ``Telescope.name``
     - ``caom.telescope_name``, defaulting to ``facility_name``
   * - ``Telescope.geoLocation{X,Y,Z}``
     - ``astropy.coordinates.EarthLocation.of_site`` applied to the facility name
   * - ``Proposal.title``
     - ``origin.title``
   * - ``Proposal.project``
     - ``obs_collection``
   * - ``Provenance.producer``
     - ``origin.publisher``
   * - ``Provenance.reference``
     - ``origin.reference_url``
   * - ``Provenance.runID``
     - the Butler RUN collection of the dataset
   * - ``Plane.calibrationLevel``
     - ``dataset_types.<X>.calib_level``
   * - ``Plane.dataProductType``
     - ``dataset_types.<X>.dataproduct_type``
   * - ``Plane.observable``
     - ``dataset_types.<X>.o_ucd``
   * - ``Position.bounds``
     - the spatial region held in the registry
   * - ``Position.dimension``
     - ``dataset_types.<X>.s_xel``
   * - ``Position.sampleSize``
     - ``caom.dataset_types.<X>.s_pixel_scale``, converted from arcsec to degrees
   * - ``Energy.bounds``
     - ``spectral_ranges``, through the record ``em_min`` and ``em_max``
   * - ``Energy.bandpassName``
     - record ``em_filter_name``
   * - ``Time.bounds`` and ``Time.exposure``
     - record ``t_min``, ``t_max`` and ``t_exptime``

``EarthLocation.of_site`` resolves ``Rubin:Simonyi``, so the ObsCore facility name is normally sufficient.
Astropy does not know every facility code, so ``caom.geo_location`` supplies the geocentric position directly when the lookup fails.

Notes on individual attributes
------------------------------

``provenance.name`` is the collection-specific common name of the process that produced the data, such as ``LSST Science Pipelines``.
It names the software, not the dataset, and CADC collections use values of the same kind.
``provenance.version`` is the version of that software, a fixed release-level value such as ``v29.0``.
The per-execution value is the Butler RUN collection, which is reported as ``Provenance.runID``.

``observation_type`` is the ``OBSTYPE``-style description of the exposure.
The ``exposure`` dimension carries an ``observation_type`` field with values such as ``science``, ``bias`` and ``dark``, so exposure-based dataset types should read it from the record with ``observation_type_fmt``.
The ``visit`` dimension has no such field, because a visit is always an on-sky science observation, so visit-based and coadd dataset types take the literal default.
That default is ``science`` rather than the CAOM-conventional ``OBJECT`` so that literal and templated values share one vocabulary.
``intent_fmt`` exists for the same reason: a ``raw`` bias is a calibration rather than a science observation.

``content_type`` varies by dataset type and is not always FITS.
It cannot reuse the ObsCore ``access_format``, which describes the DataLink response rather than the file.

``algorithm`` applies only when ``derived`` is true.
The ``caom2`` library forces a ``SimpleObservation`` to use the algorithm name ``exposure`` and requires a ``DerivedObservation`` to use anything else, so an ``algorithm`` on a non-derived dataset type is rejected, as is a derived dataset type without one.

``algorithm`` is an attribute of the Observation rather than of a plane, and its purpose is to separate an observation that is a single exposure from one that combines several.
It does not name the pipeline task that made a data product, and it does not identify a processing run.
The software is described by ``provenance``, and the RUN collection is reported as ``Provenance.runID``.
The raw, ``visit_image`` and ``difference_image`` of a visit are therefore planes of one ``SimpleObservation`` with the algorithm ``exposure``, although different pipeline tasks produced them.
A coadd combines many exposures and is a ``DerivedObservation``.
The ``deep_coadd`` and ``template_coadd`` of a tract share an Observation, which can carry only one algorithm, so the DP1 configuration names ``lsst.coadd`` for both.

Template attributes
===================

Every ``_fmt`` attribute is a :py:meth:`str.format` template expanded against one namespace holding:

- the names of the ``DataId`` attributes, for example ``{tract}`` or ``{detector}``,
- ``records`` indexed by dimension name, for example ``{records[visit].name}``,
- ``id``, the dataset UUID, ``run``, the RUN collection, and ``dataset_type``,
- every column of the ObsCore record, for example ``{obs_id}`` or ``{lsst_patch}``.

Auxiliary dataset types have no ObsCore record, so a template used for one may refer only to the data ID, ``id``, ``run`` and ``dataset_type``.

``artifact_uri_fmt`` has two further keywords, described in :ref:`lsst.dax.obscore-caom-artifact-uris`.

.. _lsst.dax.obscore-caom-artifact-uris:

Artifact URIs
=============

An artifact describes a file, so the exporter asks the datastore which files it holds for each dataset and writes one artifact for each of them.
It reads the datastore's records in bulk, with one request for the primary datasets and one for each auxiliary dataset type, and does not access the files to do so.

``artifact_uri_fmt`` is expanded once per file, with two keywords added to the template namespace:

- ``datastore_path``, the path the datastore records for the file, relative to the datastore root,
- ``butler_uri``, the absolute Butler URI of the file.
  With a remote butler this is the URL from which the Butler server offers the file.

A receiving archive that keeps the same file hierarchy can therefore prepend its own root to ``datastore_path``, which is what ``lsst:dp1/{datastore_path}`` is for.
If ``artifact_uri_fmt`` is not set, the absolute Butler URI is used.

``datastore_path`` needs a butler that reads its datastore directly.
A Butler server makes every path it reports relative, so a remote butler cannot tell whether a file is stored outside the datastore root, and the exporter refuses the keyword rather than risk writing a wrong path.

A dataset with no file in the datastore gets no artifact.
Each request reports the number of such datasets in a warning.
A butler with no datastore at all exports every observation and plane without artifacts.

A dataset stored as several files, such as a disassembled composite, gets one artifact per file.
The template must then use one of the two file keywords, because the export stops if two files of a dataset expand to the same URI.

File sizes
----------

``Artifact.contentLength`` is the size the datastore records for the file.
The datastore does not always record a size, and for a file without one the exporter asks the file store instead, at the cost of one request for each such file.
The export stops if that request fails.
A file held inside a zip archive with no recorded size is left without a ``contentLength``, because the file store can report only the size of the whole archive.

Files inside zip archives
-------------------------

The datastore records a file held inside a zip archive as the path of the archive followed by a ``#zip-path=`` fragment naming the member.
``datastore_path`` keeps that fragment, so each member has a distinct URI such as ``lsst:dp1/zips/0cdf/0cdfc33e.zip#zip-path=visit_image_1.fits``.

Files outside the datastore root
--------------------------------

A file ingested in place, as raw data usually is, lies outside the datastore root, and the datastore records its absolute URI rather than a relative path.
Such a file has no ``datastore_path`` until ``artifact_path_rewrites`` says how its location maps into the hierarchy the receiving archive uses:

.. code-block:: yaml

   caom:
     artifact_uri_fmt: "lsst:dp1/{datastore_path}"
     artifact_path_rewrites:
       - prefix: "s3://raw-bucket/LSSTComCam/"
         replacement: "raw/LSSTComCam/"

The first rule whose ``prefix`` starts the recorded URI replaces that prefix with its ``replacement``.
The export stops with an error when ``datastore_path`` is needed for a file outside the datastore root that no rule matches, because any other answer would be a guess.
Rules are never applied to a file inside the datastore root.

Identifiers are normalized for CAOM URIs
----------------------------------------

CAOM identifies an observation by a ``caom:<collection>/<observation_id>`` URI, and a URI path component may not contain a space, slash, backslash or percent character.
Dimension values legitimately contain those characters, a skymap named ``discrete/ci_hsc`` being the obvious case, and a :py:meth:`str.format` template offers no way to transform a value before substituting it.
Refusing such identifiers would therefore make whole dataset types unexportable with no configuration that could fix it.

Each expanded ``observation_id_fmt`` and ``product_id_fmt`` is instead normalized, with every space, slash, backslash and percent replaced by an underscore.
A skymap named ``discrete/ci_hsc`` yields the observation identifier ``discrete_ci_hsc-0`` rather than an error.
Each distinct substitution is reported once at ``WARNING`` level, naming the original identifier, the exported identifier and the template, so the change is never silent.

Normalization is not injective: ``a/b`` and ``a_b`` both become ``a_b``.
Collapsing two genuinely different identifiers onto one would merge unrelated records into a single observation or plane, so the exporter records the source identifier behind each normalized one and aborts if a second, different source claims it.
Observation identifiers are checked across the whole export.
Product identifiers are checked within their observation, since the same product identifier recurs legitimately across observations.

Butler RUN collection names routinely contain slashes and are **not** normalized.
``Provenance.runID`` is an ordinary string attribute rather than a URI path component, so ``HSC/runs/ci_hsc`` is recorded exactly as it appears in the repository.

Observation merging
===================

Dataset types whose ``observation_id_fmt`` templates expand to the same value contribute planes to a single Observation.
For a visit, ``raw`` contributes a calibration-level-1 plane, ``visit_image`` a level-2 plane and ``difference_image`` a level-3 plane, and CADC receives one ingestable document per visit.
This is the canonical CAOM shape, and it is the reason the exporter accumulates observations rather than streaming them.

``raw`` is identified by an exposure and ``visit_image`` by a visit, so their observation identifiers are read from different dimension records.
Rubin defines exactly one visit for each on-sky exposure and names the visit after that exposure, so ``{records[exposure].obs_id}`` and ``{records[visit].name}`` expand to the same value and the planes merge.
A calibration exposure such as a bias has no visit, and its Observation holds only the ``raw`` planes.

The grouping is entirely a property of the templates.
For DP1 the shapes are one Observation per visit with one plane per detector for visit-based data, and one Observation per tract with one plane per patch and band for coadds.
A tract observation identifier and a visit observation identifier never collide, so coadds never merge with visit data.

Two rules apply when dataset types share an observation, and both are logged.

- The first dataset type to reach an observation identifier sets the observation-level attributes.
  A later dataset type that disagrees about the ``derived`` flag, the algorithm or a templated observation type produces a warning and is ignored, because there is no basis for choosing between them.
  The other observation-level attributes are not compared.
- Two dataset types producing the same ``(observation_id, product_id)`` pair abort the export.
  Dataset types sharing an observation are expected to carry distinct product identifiers.

Memory and large exports
========================

Every observation is held in memory until the export finishes, because a single observation can gather planes from several dataset types that are queried in separate passes.
At DP1 scale this is a few thousand observations and is not a concern.
Use ``--where`` to divide a larger export into chunks.

Known gaps
==========

This command is a prototype, and the following are recorded rather than solved.

- **The dataset DOI has no home in CAOM.**
  CAOM 2.4 has no DOI attribute.
  ``Plane.creatorID`` is an IVOA dataset identifier and is not a DOI, so ``origin.citation`` is not exported.
- **There are no ``Part`` or ``Chunk`` elements.**
  CAOM 2.5 removes them, and the discovery metadata sits at plane level.
  A per-dataset WCS could be reconstructed from the registry region if they prove necessary before then, still without reading a file.
- **``s_pixel_scale`` is configured in the wrong place.**
  It is an optional ObsCore column that ``daf_butler`` does not yet populate, so the value is given in the ``caom`` section for now.
  It belongs beside ``s_xel`` in the ObsCore ``DatasetTypeConfig``, where it would fill the ObsCore column and serve both exports, and it moves there once ``daf_butler`` supports it.
  It is read through a single accessor, :py:meth:`~lsst.dax.obscore.caom_config.CaomConfig.pixel_scale_for`, so that the migration touches one function.
- **ObsCore ``s_resolution`` is never populated.**
  It is the PSF full width at half maximum, which is measured per dataset and is not available from registry records, so ``Position.resolution`` is left unset.
  It is deliberately not filled with the pixel scale, which is a different quantity.
- **Plane-to-plane provenance is not exported.**
  CAOM ``Provenance.inputs`` records the planes that a plane was derived from, for example the calibrations applied to an image, and an archive can use those links to offer the calibrations alongside the data.
  Filling it needs the calibration products to be exported as CAOM observations as well, and a source for the input relationships, which the registry records used here do not hold.
- **IVOA dataset identifiers are not exported.**
  Rubin constructs an IVOA identifier for each released dataset, as described in `DMTN-302 <https://dmtn-302.lsst.io>`_, and ObsCore carries it as ``obs_publisher_did``.
  CADC cannot use those identifiers yet.
  CAOM 2.5 changes its identifiers to URIs, which is the point at which to revisit this.
- **Only CAOM XML is written.**
  An archive that loads the Observation, Plane and Artifact metadata as delimited tables, as IRSA does, cannot use the XML documents directly.
  Supporting it needs a second writer for the observations the exporter already builds.
