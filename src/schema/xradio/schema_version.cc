/* This file is part of the CARTA Image Viewer: https://github.com/CARTAvis/carta-zarr
   Copyright 2026- Academia Sinica Institute of Astronomy and Astrophysics (ASIAA),
   Associated Universities, Inc. (AUI) and the Inter-University Institute for Data Intensive Astronomy (IDIA)
   SPDX-License-Identifier: GPL-3.0-or-later
*/

#include "schema_version.h"

#include "attributes.h"

#include <algorithm>

namespace carta::zarr::internal::xradio {

namespace {

// Why a store does not conform, or nothing when it does. A store's version is only a claim, so this
// checks the three things that every version requires and that reading the store depends on, rather
// than the whole schema:
//
// - It has data groups.
// - The sky its data groups name, if they name one, is an array. Whether the sky is typed "sky" is
//   checked by qualification, as for every image a data group names (ADR 0001). The schema does not
//   require a sky: a store of aperture-plane images, or of a point spread function alone, is well
//   formed without one.
// - Its frequency coordinate, if it has one, gives a frame and units. The schema requires these of
//   every store, with or without a sky.
std::optional<Diagnostic> WhyNotConforming(const Store& store, const std::string& version) {
    const auto not_conforming = [&](const std::string& why, std::string node_path) {
        return Diagnostic{DiagnosticCode::invalid_metadata,
                          "The store names XRADIO image schema " + version + ", but " + why, std::move(node_path)};
    };
    const auto* const groups = MemberObject(store.RootAttributes(), "data_groups");
    if (groups == nullptr) {
        return not_conforming("it has no data_groups", "/attributes/data_groups");
    }
    // The base group's sky, which is the one XRADIO writes first; another group's when it has none.
    std::string sky;
    if (const auto* const base = MemberObject(*groups, "base")) {
        sky = AttributeString(*base, "sky");
    }
    for (auto group = groups->begin(); sky.empty() && group != groups->end(); ++group) {
        sky = AttributeString(group.value(), "sky");
    }
    if (!sky.empty()) {
        const auto& image = store.ReadArrayMetadata(sky);
        if (!image) {
            return not_conforming("its data groups name " + sky + " as the sky, which is not an array", sky);
        }
    }
    if (const auto& frequency = store.ReadArrayMetadata("frequency"); frequency) {
        const auto& attributes = frequency.value().attributes;
        if (AttributeString(attributes, "frame").empty() || AttributeString(attributes, "units").empty()) {
            return not_conforming("its frequency coordinate has no frame or no units", "frequency");
        }
    }
    return std::nullopt;
}

// The tested versions as a list, such as "0.0.2 and 0.0.3".
std::string TestedVersions() {
    std::string listed;
    for (std::size_t i = 0; i < kTestedSchemaVersions.size(); ++i) {
        listed += (i == 0                                  ? ""
                   : i + 1 == kTestedSchemaVersions.size() ? " and "
                                                           : ", ") +
                  std::string(kTestedSchemaVersions[i]);
    }
    return listed;
}

}  // namespace

SchemaVersionCheck CheckSchemaVersion(const Store& store) {
    SchemaVersionCheck checked;
    const auto* const named = Member(store.RootAttributes(), "schema_version");
    if (named == nullptr) {
        checked.refusal = Diagnostic{DiagnosticCode::unsupported_schema_version,
                                     "The store names no XRADIO image schema version, as XRADIO 1.2.4 and earlier "
                                     "wrote. This library reads a store that names its version, as XRADIO 1.2.5 and "
                                     "later write, and is tested with schema " +
                                         TestedVersions() + ". Write it again with XRADIO 1.2.5 or later",
                                     "/attributes/schema_version"};
        return checked;
    }
    if (!named->is_string() || named->get<std::string>().empty()) {
        checked.refusal = Diagnostic{DiagnosticCode::unsupported_schema_version,
                                     "The store's XRADIO image schema version is " + named->dump() +
                                         ". This library reads a version written as a string, such as \"" +
                                         std::string(kLatestTestedSchemaVersion) + "\", as XRADIO writes it",
                                     "/attributes/schema_version"};
        return checked;
    }
    checked.version = named->get<std::string>();
    checked.untested = std::find(kTestedSchemaVersions.begin(), kTestedSchemaVersions.end(), checked.version) ==
                       kTestedSchemaVersions.end();
    checked.refusal = WhyNotConforming(store, checked.version);
    return checked;
}

Diagnostic UntestedSchemaVersion(const std::string& version) {
    return Diagnostic{DiagnosticCode::untested_schema_version,
                      "The store names XRADIO image schema " + version +
                          ", which this library is not tested with. It is tested with " + TestedVersions() +
                          ", and reads the store as " + std::string(kLatestTestedSchemaVersion) +
                          ". A field that this schema names differently is read as missing",
                      "/attributes/schema_version"};
}

}  // namespace carta::zarr::internal::xradio
