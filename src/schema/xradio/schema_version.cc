/* This file is part of the CARTA Image Viewer: https://github.com/CARTAvis/carta-zarr
   Copyright 2026- Academia Sinica Institute of Astronomy and Astrophysics (ASIAA),
   Associated Universities, Inc. (AUI) and the Inter-University Institute for Data Intensive Astronomy (IDIA)
   SPDX-License-Identifier: GPL-3.0-or-later
*/

#include "schema_version.h"

#include "attributes.h"

#include <array>
#include <charconv>
#include <cstdint>

namespace carta::zarr::internal::xradio {

namespace {

using VersionNumbers = std::array<std::uint64_t, 3>;

// The three numbers of a version such as "0.0.10", or nothing when it is written another way.
std::optional<VersionNumbers> ParseVersion(std::string_view version) {
    VersionNumbers numbers{};
    const char* next = version.data();
    const char* const end = version.data() + version.size();
    for (std::size_t part = 0; part < numbers.size(); ++part) {
        if (part > 0) {
            if (next == end || *next != '.') {
                return std::nullopt;
            }
            ++next;
        }
        const auto [stop, error] = std::from_chars(next, end, numbers[part]);
        if (error != std::errc{}) {
            return std::nullopt;
        }
        next = stop;
    }
    if (next != end) {
        return std::nullopt;
    }
    return numbers;
}

// Why a store naming a version that is read does not conform, or nothing when it does. A store's
// version is only a claim, so this checks the three things that every version read requires and that
// reading the store depends on, rather than the whole schema:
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

}  // namespace

SchemaVersionCheck CheckSchemaVersion(const Store& store) {
    SchemaVersionCheck checked;
    const auto* const named = Member(store.RootAttributes(), "schema_version");
    const std::string read_versions = "it reads schema " + std::string(kEarliestSchemaVersion) + " and later";
    if (named == nullptr) {
        checked.refusal = Diagnostic{DiagnosticCode::unsupported_schema_version,
                                     "The store names no XRADIO image schema version, as XRADIO 1.2.4 and earlier "
                                     "wrote. This library does not read it; " +
                                         read_versions + ". Write it again with XRADIO 1.2.5 or later",
                                     "/attributes/schema_version"};
        return checked;
    }
    if (named->is_string()) {
        checked.version = named->get<std::string>();
    }
    const auto numbers = named->is_string() ? ParseVersion(checked.version) : std::nullopt;
    if (!numbers || *numbers < *ParseVersion(kEarliestSchemaVersion)) {
        const std::string named_as = named->is_string() ? checked.version : named->dump();
        checked.refusal =
            Diagnostic{DiagnosticCode::unsupported_schema_version,
                       "XRADIO image schema " + named_as + " is not one this library reads; " + read_versions,
                       "/attributes/schema_version"};
        return checked;
    }
    checked.untested = *ParseVersion(kTestedSchemaVersion) < *numbers;
    checked.refusal = WhyNotConforming(store, checked.version);
    return checked;
}

Diagnostic UntestedSchemaVersion(const std::string& version) {
    return Diagnostic{
        DiagnosticCode::untested_schema_version,
        "The store names XRADIO image schema " + version + ", which is later than " +
            std::string(kTestedSchemaVersion) + ", the latest this library is tested with. It is read as " +
            std::string(kTestedSchemaVersion) + ". A field that the later schema renamed is read as missing",
        "/attributes/schema_version"};
}

}  // namespace carta::zarr::internal::xradio
