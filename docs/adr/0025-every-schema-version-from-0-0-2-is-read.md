# Every XRADIO image schema version from 0.0.2 is read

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

## Decision

**Which versions.** A store is read when it names a version of exactly three numbers, from 0.0.2 on,
compared number by number, so 0.0.10 is later than 0.0.9. A different major version is read too. A
store that names no version, an earlier one, or one written another way (`0.1`, `0.0.3.dev1`, a
number) is refused with `unsupported_schema_version`, as before.

**The same checks.** Every version read is held to ADR 0022's checks. The store has data groups. The
sky they name is an array. The frequency coordinate has `frame` and `units`. A store that fails them is refused with
`invalid_metadata` and `invalid_schema`.

**A later version than tested.** `kTestedSchemaVersion` in `src/schema/xradio/schema_version.h` is the
latest version this library is tested with, 0.0.3. A store that names a later one is read as 0.0.3,
and the probe adds `DiagnosticCode::untested_schema_version` last:

- When the store opens, the diagnostic reaches `DatasetDescriptor::diagnostics`. `Dataset::Open` does
  not return it. Each image that opens has it last in `ImageDescriptor::diagnostics` too, because a
  renamed field is read as missing in that image's description. A consumer that reports only an
  image's diagnostics, as carta-backend does, then reports it as well.
- When the store is refused, its first diagnostic is still the reason, so the error code is too. The
  reason's message adds that the version is later than the tested one. When no image is recognized and
  nothing else is said, the reason is an `invalid_metadata` diagnostic saying so.
- Zarr that is not an image dataset is not given it, whatever version it names.

A dataset reports the version its store names, so `schema_version` is no longer always `"0.0.2"`.

## Consequences

Fields that are read when present, and empty or default when absent, are not checked: an image's
`units`, `rest_frequency`, `channel_width`, the time's `scale` and `format`, `doppler_type`,
`sub_type`, the beam's `beam_fit_params`, the observation fields, and the data groups' `flag`. A later
version that renames one of them is read with that field missing. A renamed `flag` link opens the
image without its mask. This is the risk accepted, and `untested_schema_version` points at it.

When the pinned XRADIO is raised, its conformance fixtures are written again, the conformance test
reports what the new version broke, and `kTestedSchemaVersion` is raised to what it writes.

The fixtures written with zarr-python stay 0.0.2, and the conformance fixtures are 0.0.3, so both
versions are tested.

Adding a `DiagnosticCode` changes the ABI, so this goes into 0.5.0.
