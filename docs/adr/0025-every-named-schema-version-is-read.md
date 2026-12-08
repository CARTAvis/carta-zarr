# Every XRADIO image schema version a store names is read

*Supersedes the version rules of [ADR 0022](0022-a-store-is-read-by-the-schema-version-it-names.md)
and [ADR 0023](0023-only-xradio-image-schema-0-0-2-is-read.md): which versions are read, and that any
other version is refused. Their conformance checks and the rules that are not about versions stand.*

## Context

ADR 0023 read only schema 0.0.2 and refused every other version, so that a new version would be read
only after this library had been checked against it. XRADIO 1.3.1 writes schema 0.0.3. Compared with
0.0.2, it only adds an optional complex `VOLTAGE_PATTERN` (type `"voltage_pattern"`) and a data group
role `voltage_pattern` that names it. Nothing this library reads changed, but every store that 1.3.1
writes was refused until carta-zarr and carta-backend were released again.

XRADIO may change its schema version often, and the list of read versions protected less than it
cost:

- The version is still 0.0.x, so its number does not say whether a change is compatible.
- A change that makes CARTA show wrong data does not have to change the version. XRADIO 1.3.1's FITS
  and CASA readers turn a decreasing frequency axis around, and that is not a schema change.
- The fields that decide whether an image opens are checked against the store whatever the version
  says: the data groups, each image's `type` and plane coordinates, and the frequency coordinate's
  `frame` and `units`.
- A rule about the form of a version refuses stores that these checks would read correctly, such as
  one from a development build of XRADIO that names `0.0.4.dev1`.

## Decision

**Which versions.** A store is read whatever version it names, as long as `schema_version` is a
string that is not empty. Issue #82 asked for versions of three numbers from 0.0.2 on. This is looser:
`0.1`, `0.0.4.dev1` and `0.0.1` are read too. A store with no `schema_version`, as XRADIO 1.2.4 and
earlier wrote, is still refused with `unsupported_schema_version`, and the message says to write it
again with XRADIO 1.2.5 or later. Such a store would fail the checks below anyway, but with a message
about a missing field. A `schema_version` that is empty or not a string is refused the same way,
because XRADIO always writes a string, and a number would be reported in a form the store does not
hold.

**The same checks.** Every version is held to ADR 0022's checks. The store has data groups. The sky
they name is an array. The frequency coordinate has `frame` and `units`. A store that fails them is
refused with `invalid_metadata` and `invalid_schema`.

**An untested version.** `kTestedSchemaVersions` in `src/schema/xradio/schema_version.h` lists the
versions this library is tested with, 0.0.2 and 0.0.3. A store that names any other version is read
as the latest of them, and the probe adds `DiagnosticCode::untested_schema_version` last. Versions are
not compared, so an earlier or a later version is untested alike.

- When the store opens, the diagnostic reaches `DatasetDescriptor::diagnostics`. `Dataset::Open` does
  not return it. Each image that opens has it last in `ImageDescriptor::diagnostics` too, because a
  field that the schema names differently is read as missing in that image's description. A consumer
  that reports only an image's diagnostics, as carta-backend does, then reports it as well.
- When the store is refused, its first diagnostic is still the reason, so the error code is too. The
  reason's message adds that the version is not a tested one. When no image is recognized and nothing
  else is said, the reason is an `invalid_metadata` diagnostic saying so.
- Zarr that is not an image dataset is not given it, whatever version it names.

A dataset reports the version its store names, so `schema_version` is no longer always `"0.0.2"`.

## Consequences

Fields that are read when present, and empty or default when absent, are not checked: an image's
`units`, `rest_frequency`, `channel_width`, the time's `scale` and `format`, `doppler_type`,
`sub_type`, the beam's `beam_fit_params`, the observation fields, and the data groups' `flag`. An
untested version that names one of them differently is read with that field missing. A renamed `flag` link opens the
image without its mask. This is the risk accepted, and `untested_schema_version` points at it.

When the pinned XRADIO is raised, its conformance fixtures are written again, the conformance test
reports what the new version broke, and what it writes is added to `kTestedSchemaVersions`.

The fixtures written with zarr-python stay 0.0.2, and the conformance fixtures are 0.0.3, so both
versions are tested.

Adding a `DiagnosticCode` changes the ABI, so this goes into 0.5.0.
