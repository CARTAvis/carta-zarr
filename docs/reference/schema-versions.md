# Schema versions and reading rules

Three version numbers describe different things:

| Version | Meaning |
|---|---|
| carta-zarr 0.4.0 | The C++ library and its API/ABI |
| XRADIO 1.3.1 | The Python package used to write the current conformance fixtures |
| Image schema 0.0.3 | The layout declared in the dataset's root `schema_version` attribute, and the latest one tested |

The schema profile that reads it is `kXradioImageSchema` (`xradio.image`). Do not compare the dataset's schema version to the installed
C++ library's version.

## How a store is read

carta-zarr reads every XRADIO image schema version a dataset declares, and is
tested with 0.0.2 and 0.0.3. XRADIO 1.2.5 to 1.3.0 write 0.0.2, and XRADIO
1.3.1 writes 0.0.3. Versions are not compared: any other version, earlier,
later or written another way, such as `0.0.4.dev1`, is untested.

| Dataset metadata | Result | First diagnostic, error code |
|---|---|---|
| Declares 0.0.2 or 0.0.3 and meets the checks | Read | None |
| Declares any other version and meets the checks | Read | An `untested_schema_version` diagnostic, last, on the dataset and on each image |
| Declares a version but fails the checks | Refused | `invalid_metadata` diagnostic with the reason; `invalid_schema` error |
| An image dataset that declares no version, as XRADIO 1.2.4 and earlier wrote | Refused | `unsupported_schema_version` |
| An image dataset whose `schema_version` is empty or not a string | Refused | `unsupported_schema_version` |

The checks require data groups; when they name a sky, an array of that
name; and, when the frequency coordinate is readable, its `frame` and `units`.
An image a data group names must be typed as the role it is named in: a `sky`
typed otherwise is malformed, with an `invalid_metadata` diagnostic on it.
They apply even to a store that declares 0.0.2: XRADIO 1.2.5 stamps 0.0.2 on an
older store it upgrades on read, whether or not the upgrade reached those
fields. A store whose data groups name no sky, such as an aperture plane or a
point spread function alone, is not refused for that: it is decided by what it
holds. A real aperture-plane image opens; a store of complex ones alone is a
non-match whose diagnostic says they are not openable. Ordinary image and
coordinate validation applies after them.

For a refused image dataset, `ProbeSchema` returns `kind == invalid` with the
reason as its first diagnostic, and `Dataset::Open` returns an error with the
code above. `unsupported_schema_version` means the store names no version, or
its `schema_version` is empty or not a string; write it again with XRADIO 1.2.5
or later. `invalid_schema` means the store is malformed. A non-image Zarr dataset is a non-match whether or not
it has a root `schema_version`.

`SchemaProbeResult::schema_version` reports what the store declares, and is
empty for one that declares nothing.

An untested version is read as 0.0.3. Some fields are read when present,
and are empty or default when absent: an image's `units`, `rest_frequency`,
`channel_width`, the time's `scale` and `format`, `doppler_type`, `sub_type`,
the beam's `beam_fit_params`, the observation fields, and the data groups'
`flag`. A schema that names one of them differently is read with that field
missing, and a renamed `flag` opens the image without its mask. The
`untested_schema_version` diagnostic says that this may have happened. When
such a store is refused, the reason says that its version is not a tested
one.

Schema 0.0.3 adds a complex `VOLTAGE_PATTERN` and a data group role
`voltage_pattern` that names it. A voltage pattern is not an image here, and
it is not listed.

## Metadata differences that matter to applications

- **Default image:** the listing puts the data groups' own images first: the
  base group's `sky` (or `aperture`), then every other group's by group name.
  The other images follow, XRADIO's own names (`SKY`, `SKY_MODEL`, …) first,
  then by name. The default is the first openable one, so a dataset whose
  base sky does not open defaults to another group's sky.
- **Which variables are images:** those typed as one of the schema's images
  (`sky`, `point_spread_function`, `primary_beam`, `mask`, `aperture`,
  `visibility`, `uv_sampling`). An untyped variable is not listed.
- **Flags:** an image's flag is the one its own `flag` attribute declares, or
  for a sky image the one its data group declares. With none declared, a sky
  image has no flag, and any other image's is the variable named
  `FLAG_<image>`, when it can mask the image.
- **Image subtype:** `ImageDescriptor::sub_type` describes what is measured,
  for example `Intensity`, `SpectralIndex` or `OpticalDepth`, and is empty
  when the image does not name one.
  This field is on the opened image descriptor, not `ImageEntry`.
- **Spectral frame and units:** read from `frequency`'s `frame` and `units`.
  `SpectralCoordinate::reference_frame` is the frame in casacore's names, as 0.0.2
  writes it, such as `LSRK` or `GEO`. The reference frequency's `observer` is
  not read.
- **Velocity convention:** read from `velocity`'s `doppler_type` into
  `SpectralCoordinate::doppler_type`, as written, such as `radio` or `z`
  (optical). It is empty when the store names none. A value that the schema
  does not allow is reported as written, case and all, with an
  `invalid_metadata` diagnostic. A value that is not a string, or a
  `velocity` that cannot be read, is left out with one.
- **Single-channel images:** a finite, nonzero `channel_width`
  can supply `SpectralCoordinate::increment`, with reference pixel 1 and the
  single frequency as reference value. The width's unit must be absent or match
  the spectral unit. Multi-channel increments still come from their samples;
  a missing or invalid width does not invent a spacing.
- **Observation dates:** use `ObservationInfo::observation_mjd` (Modified Julian Date, MJD) and `time_scale`.
  `date_obs` has been removed; string-valued observation dates and numeric
  equinox forms not written by XRADIO are not interpreted, and neither is a
  numeric date without a format.
- **Pointing center:** read from the image's `pointing_center` into
  `ObservationInfo::pointing_center`, in degrees, its frame named as the
  reference direction's is. XRADIO's FITS reader writes `OBSRA`/`OBSDEC`, or
  the reference direction when the file has neither; both are reported.
- **User keywords:** the dataset's `user` and the image's, merged with the
  image's winning, are `ImageDescriptor::user_keywords`, sorted by name. A
  boolean, an integer, a number or a string is reported; any other value is
  left out with an `unsupported_data_type` diagnostic naming it.

- **Integer sky images:** XRADIO's FITS reader keeps an integer FITS image's
  type, although the schema allows only float32 and float64. Such an image
  opens, `ImageDescriptor::stored_type` reports its type, and its pixels are
  read as float32 like any other.

The tests cover XRADIO 1.3.1's own 0.0.3 conversions, including a single-channel
continuum image, and stores of 0.0.2. See [ADR 0025 (architecture decision record)](https://github.com/CARTAvis/carta-zarr/blob/dev/docs/adr/0025-every-named-schema-version-is-read.md)
for the compatibility policy and the
[fixture notes](https://github.com/CARTAvis/carta-zarr/blob/dev/tests/data/README.md)
for how these datasets were produced.

To move an application from carta-zarr 0.1, see the [changelog](../changelog.md).
