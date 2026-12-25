// "Sliced Info": what changed since the last slice, time and filament per part (doc/Fork features.md, sections 58 and 59).

#include <catch2/catch_test_macros.hpp>

#include "libslic3r/Print.hpp"
#include "slic3r/GUI/GUI.hpp"
#include "slic3r/GUI/SlicedInfoText.hpp"

using namespace Slic3r;
using namespace Slic3r::GUI;

namespace {

SliceTotals totals(unsigned int id, double time, double weight, double filament = 10000., std::set<ObjectID> objects = { ObjectID(7) })
{
    SliceTotals out;
    out.id       = id;
    out.time     = time;
    out.weight   = weight;
    out.filament = filament;
    out.objects  = std::move(objects);
    return out;
}

std::string change(const SliceTotals& previous, const SliceTotals& current)
{
    return into_u8(slice_change_text(previous, current));
}

PrintStatistics::Part part(size_t object, const std::string& name, double minutes, double weight)
{
    PrintStatistics::Part out;
    out.name              = name;
    out.object_id         = ObjectID(object);
    out.normal_print_time = 60. * minutes;
    out.weight            = weight;
    out.used_filament     = weight * 330.;
    return out;
}

PrintStatistics statistics(std::vector<PrintStatistics::Part> parts)
{
    PrintStatistics out;
    out.no_part = part(0, "", 5., 0.75);
    out.parts   = std::move(parts);
    for (const PrintStatistics::Part& p : out.parts)
        out.total_weight += p.weight;
    out.total_weight += out.no_part.weight;
    return out;
}

} // namespace

TEST_CASE("Sliced Info: the change since the last slice", "[SlicedInfo]")
{
    const SliceTotals before = totals(1, 3600., 40.);
    CHECK(change(before, totals(2, 3600. + 17 * 60., 46.)) == "+17m, +6.00 g");
    CHECK(change(before, totals(2, 3600. - 25., 39.5)) == "-25s, -0.50 g");
    CHECK(change(before, totals(2, 3600. + 3780., 40.)) == "+1h3m, same filament");
    CHECK(change(before, totals(2, 3600., 41.25)) == "same time, +1.25 g");
    CHECK(change(before, totals(2, 3600.2, 40.001)) == "no change");
    // A filament without a density has no weight.
    CHECK(change(totals(1, 3600., 0., 10000.), totals(2, 3660., 0., 12500.)) == "+1m, +2.50 m");
    CHECK(change(totals(1, 3600., 0., 10000.), totals(2, 3660., 30., 12500.)) == "+1m, +2.50 m");
}

TEST_CASE("Sliced Info: which slice the current one is compared with", "[SlicedInfo]")
{
    SliceHistory history;
    CHECK(history.previous(0) == nullptr);
    history.set(0, totals(1, 100., 1.));
    CHECK(history.previous(0) == nullptr);
    history.set(0, totals(2, 200., 2.));
    REQUIRE(history.previous(0) != nullptr);
    CHECK(history.previous(0)->time == 100.);

    SECTION("the same slice shown again, for example after exporting it") {
        history.set(0, totals(2, 200., 2.));
        REQUIRE(history.previous(0) != nullptr);
        CHECK(history.previous(0)->time == 100.);
    }
    SECTION("every bed has its own") {
        history.set(1, totals(3, 300., 3.));
        CHECK(history.previous(1) == nullptr);
        CHECK(history.previous(0)->time == 100.);
        history.set(0, totals(4, 400., 4.));
        CHECK(history.previous(0)->time == 200.);
    }
    SECTION("another project") {
        history.set(0, totals(3, 300., 3., 1000., { ObjectID(8) }));
        CHECK(history.previous(0) == nullptr);
        history.set(0, totals(4, 400., 4., 1000., { ObjectID(8), ObjectID(9) }));
        REQUIRE(history.previous(0) != nullptr);
        CHECK(history.previous(0)->time == 300.);
    }
}

TEST_CASE("Sliced Info: a line per object", "[SlicedInfo]")
{
    SECTION("copies in one line, the rest at the end") {
        const std::vector<PartLine> lines = part_lines(statistics({
            part(1, "Clip", 10., 1.5), part(1, "Clip", 11., 1.5), part(1, "Clip", 12., 1.5), part(2, "Cover", 75., 20.) }));
        REQUIRE(lines.size() == 3);
        CHECK(into_u8(lines[0].name) == "3 x Clip");
        CHECK(into_u8(lines[0].time) == "33m");
        CHECK(into_u8(lines[0].filament) == "4.50");
        // The single copies.
        CHECK(lines[0].tooltip.Contains("Copy 3: 12m, 1.50 g"));
        CHECK(into_u8(lines[1].name) == "Cover");
        CHECK(into_u8(lines[1].time) == "1h15m");
        CHECK(into_u8(lines[1].filament) == "20.00");
        CHECK_FALSE(lines[1].tooltip.Contains("Copy"));
        CHECK(into_u8(lines[2].time) == "5m");
        CHECK(into_u8(lines[2].filament) == "0.75");
        CHECK(part_lines_unit(statistics({ part(1, "Clip", 10., 1.5) })) == "g");
    }
    SECTION("two objects of the same name are two lines") {
        CHECK(part_lines(statistics({ part(1, "Clip", 10., 1.5), part(2, "Clip", 10., 1.5) })).size() == 3);
    }
    SECTION("one part, or no labels in the G-code: no table") {
        CHECK(part_lines(statistics({ part(1, "Clip", 10., 1.5) })).empty());
        CHECK(part_lines(statistics({})).empty());
    }
    SECTION("many objects: the small ones together") {
        std::vector<PrintStatistics::Part> parts;
        for (size_t i = 1; i <= 20; ++i)
            parts.emplace_back(part(i, "Part " + std::to_string(i), i == 3 ? 100. : double(i), 1.));
        const std::vector<PartLine> lines = part_lines(statistics(parts), 12);
        REQUIRE(lines.size() == 14);
        // Part 3 and 10 to 20 take the most time, in the order of the object list.
        CHECK(into_u8(lines[0].name) == "Part 3");
        CHECK(into_u8(lines[1].name) == "Part 10");
        CHECK(into_u8(lines[11].name) == "Part 20");
        CHECK(into_u8(lines[12].name) == "8 other objects");
        CHECK(into_u8(lines[12].time) == "42m"); // 1 + 2 + 4 to 9
        CHECK(into_u8(lines[12].filament) == "8.00");
        CHECK(lines[12].tooltip.Contains("Part 9: 9m"));
    }
    SECTION("a filament without a density: in meters") {
        PrintStatistics without = statistics({ part(1, "Clip", 10., 0.), part(2, "Cover", 10., 0.) });
        without.total_weight           = 0.;
        without.no_part.weight         = 0.;
        without.parts[0].used_filament = 1500.;
        CHECK(part_lines_unit(without) == "m");
        CHECK(into_u8(part_lines(without)[0].filament) == "1.50");
    }
}
