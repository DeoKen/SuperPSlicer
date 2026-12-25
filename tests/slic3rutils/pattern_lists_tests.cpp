// The infill pattern lists: heading "Decorative" and pictures (doc/Fork features.md, section 56).

#include <catch2/catch_test_macros.hpp>

#include <string>
#include <tuple>
#include <vector>

#include <boost/filesystem.hpp>

#include "libslic3r/PrintConfig.hpp"
#include "slic3r/GUI/Widgets/DropDown.hpp"
#include "test_utils.hpp"

using namespace Slic3r;

TEST_CASE("Pattern lists: the decorative patterns are at the end", "[PatternLists]")
{
    // The setting, how many normal and how many decorative patterns it has.
    const std::vector<std::tuple<std::string, size_t, size_t>> lists {
        { "fill_pattern", 16, 3 }, { "top_fill_pattern", 5, 11 }, { "bottom_fill_pattern", 5, 11 } };
    for (const auto& [key, normal, decorative] : lists) {
        INFO(key);
        const ConfigOptionEnumDef& list = *print_config_def.get(key)->enum_def;
        REQUIRE(list.values().size() == normal + decorative);
        for (size_t i = 0; i < list.values().size(); ++i) {
            INFO(list.value(int(i)));
            CHECK(is_decorative_infill(InfillPattern(list.index_to_enum(int(i)))) == (i >= normal));
        }
    }
}

TEST_CASE("Pattern lists: every pattern has a picture and is read by its name", "[PatternLists]")
{
    const boost::filesystem::path icons = boost::filesystem::path(TEST_DATA_DIR) / ".." / ".." / "resources" / "icons";
    for (const char* key : { "fill_pattern", "top_fill_pattern", "bottom_fill_pattern" }) {
        const ConfigOptionDef&     def  = *print_config_def.get(key);
        const ConfigOptionEnumDef& list = *def.enum_def;
        for (size_t i = 0; i < list.values().size(); ++i) {
            INFO(key << " = " << list.value(int(i)));
            CHECK(boost::filesystem::exists(icons / ("fill_" + list.value(int(i)) + ".svg")));
            // Projects and profiles keep the name, not the place in the list.
            DynamicPrintConfig config;
            config.set_deserialize_strict(key, list.value(int(i)));
            CHECK(config.option(key)->getInt() == list.index_to_enum(int(i)));
            CHECK(config.opt_serialize(key) == list.value(int(i)));
        }
    }
}

TEST_CASE("Headings in a list have rows of their own", "[PatternLists]")
{
    DropDownHeadings headings;
    SECTION("no heading") {
        CHECK(headings.row_count(4) == 4);
        for (int i = 0; i < 4; ++i) {
            CHECK(headings.row_of_item(i) == i);
            CHECK(headings.item_of_row(i, 4) == i);
            CHECK(headings.text_of_row(i) == nullptr);
        }
        CHECK(headings.item_of_row(-1, 4) == -1);
        CHECK(headings.item_of_row(4, 4) == -1);
    }
    SECTION("one in the middle") {
        // a b [Decorative] c d
        headings.add(2, "Decorative");
        CHECK(headings.row_count(4) == 5);
        const std::vector<int> rows = { 0, 1, 3, 4 };
        for (int i = 0; i < 4; ++i) {
            CHECK(headings.row_of_item(i) == rows[i]);
            CHECK(headings.item_of_row(rows[i], 4) == i);
        }
        CHECK(headings.item_of_row(2, 4) == -1);
        REQUIRE(headings.text_of_row(2) != nullptr);
        CHECK(*headings.text_of_row(2) == "Decorative");
        CHECK(headings.item_of_row(5, 4) == -1);
    }
    SECTION("two, the first one on top") {
        // [One] a [Two] b c
        headings.add(0, "One");
        headings.add(1, "Two");
        CHECK(headings.row_count(3) == 5);
        const std::vector<int> rows = { 1, 3, 4 };
        for (int i = 0; i < 3; ++i) {
            CHECK(headings.row_of_item(i) == rows[i]);
            CHECK(headings.item_of_row(rows[i], 3) == i);
        }
        CHECK(headings.item_of_row(0, 3) == -1);
        CHECK(headings.item_of_row(2, 3) == -1);
    }
    SECTION("cleared") {
        headings.add(1, "One");
        headings.clear();
        CHECK(headings.row_count(3) == 3);
    }
}
