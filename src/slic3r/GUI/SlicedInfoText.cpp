#include "SlicedInfoText.hpp"

#include <algorithm>
#include <cmath>

#include "libslic3r/Print.hpp"
#include "libslic3r/Utils.hpp"

#include "GUI.hpp"
#include "I18N.hpp"
#include "format.hpp"

namespace Slic3r {
namespace GUI {

namespace {

wxString time_text(double seconds)
{
    return from_u8(short_time_ui(get_time_dhms(float(seconds))));
}

wxString filament_text(double weight, double filament)
{
    return weight > 0. ? wxString::Format("%.2f", weight) : wxString::Format("%.2f", filament * 0.001);
}

// "1h2m, 17.45 g, 5.85 m, cost 0.44"
wxString numbers_text(double time, double weight, double filament, double cost)
{
    wxString text = time_text(time);
    if (weight > 0.)
        text += wxString::Format(", %.2f g", weight);
    text += wxString::Format(", %.2f m", filament * 0.001);
    if (cost > 0.)
        text += ", " + format_wxstr(_L("cost %1%"), wxString::Format("%.2f", cost));
    return text;
}

wxString sign_text(double difference)
{
    return difference > 0. ? wxString("+") : wxString("-");
}

// " (+12.3 %)"
wxString percent_text(double before, double now)
{
    return before > 0. ? wxString::Format(" (%+.1f %%)", 100. * (now - before) / before) : wxString();
}

PrintStatistics::Part operator+(PrintStatistics::Part sum, const PrintStatistics::Part& part)
{
    sum.normal_print_time += part.normal_print_time;
    sum.silent_print_time += part.silent_print_time;
    sum.used_filament     += part.used_filament;
    sum.weight            += part.weight;
    sum.cost              += part.cost;
    return sum;
}

} // namespace

SliceTotals::SliceTotals(unsigned int id, std::set<ObjectID> objects, const PrintStatistics& statistics) :
    id(id), objects(std::move(objects)), time(statistics.normal_print_time_seconds), weight(statistics.total_weight),
    filament(statistics.total_used_filament), cost(statistics.total_cost)
{}

void SliceHistory::set(size_t bed, const SliceTotals& slice)
{
    Slices& slices = m_beds[bed];
    if (slice.id != slices.current.id)
        slices.previous = std::move(slices.current);
    slices.current = slice;
}

const SliceTotals* SliceHistory::previous(size_t bed) const
{
    const auto it = m_beds.find(bed);
    if (it == m_beds.end() || it->second.previous.id == 0)
        return nullptr;
    const std::set<ObjectID>& objects = it->second.current.objects;
    const std::set<ObjectID>& before  = it->second.previous.objects;
    return std::any_of(objects.begin(), objects.end(), [&before](const ObjectID& id) { return before.count(id) > 0; }) ?
        &it->second.previous : nullptr;
}

wxString slice_change_text(const SliceTotals& previous, const SliceTotals& current)
{
    // In grams if both have a weight.
    const bool   grams    = previous.weight > 0. && current.weight > 0.;
    const double time     = current.time - previous.time;
    const double filament = grams ? current.weight - previous.weight : (current.filament - previous.filament) * 0.001;
    // What is not visible in the numbers is no change.
    const bool   time_changed     = std::abs(time) >= 0.5;
    const bool   filament_changed = std::abs(filament) >= 0.005;
    if (!time_changed && !filament_changed)
        return _L("no change");
    return (time_changed ? sign_text(time) + time_text(std::abs(time)) : _L("same time")) + ", " +
        (filament_changed ? wxString::Format(grams ? "%+.2f g" : "%+.2f m", filament) : _L("same filament"));
}

wxString slice_change_tooltip(const SliceTotals& previous, const SliceTotals& current)
{
    auto line = [](const wxString& name, const wxString& before, const wxString& now, const wxString& percent) {
        return "\n" + name + ": " + before + " " + wxString(wchar_t(0x2192)) + " " + now + percent;
    };
    wxString text = _L("The last slice of this bed compared with the one before:");
    text += line(_L("Time"), from_u8(get_time_dhms(float(previous.time))), from_u8(get_time_dhms(float(current.time))),
        percent_text(previous.time, current.time));
    if (previous.weight > 0. && current.weight > 0.)
        text += line(_L("Filament"), wxString::Format("%.2f g", previous.weight), wxString::Format("%.2f g", current.weight),
            percent_text(previous.weight, current.weight));
    text += line(_L("Filament"), wxString::Format("%.2f m", previous.filament * 0.001), wxString::Format("%.2f m", current.filament * 0.001),
        percent_text(previous.filament, current.filament));
    if (previous.cost > 0. && current.cost > 0.)
        text += line(_L("Cost"), wxString::Format("%.2f", previous.cost), wxString::Format("%.2f", current.cost),
            percent_text(previous.cost, current.cost));
    return text;
}

wxString part_lines_unit(const PrintStatistics& statistics)
{
    return statistics.total_weight > 0. ? "g" : "m";
}

std::vector<PartLine> part_lines(const PrintStatistics& statistics, size_t max_objects)
{
    if (statistics.parts.size() < 2)
        return {};

    // The copies of an object are next to each other.
    struct Object { PrintStatistics::Part sum; std::vector<const PrintStatistics::Part*> copies; };
    std::vector<Object> objects;
    for (const PrintStatistics::Part& part : statistics.parts)
        if (objects.empty() || objects.back().sum.object_id != part.object_id)
            objects.push_back({ part, { &part } });
        else {
            objects.back().sum = objects.back().sum + part;
            objects.back().copies.emplace_back(&part);
        }

    // The time an object needs to get a line of its own. The lines stay in the order of the objects.
    std::vector<Object> others;
    if (objects.size() > max_objects) {
        std::vector<size_t> order(objects.size());
        for (size_t i = 0; i < order.size(); ++i)
            order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&objects](size_t a, size_t b) {
            return objects[a].sum.normal_print_time > objects[b].sum.normal_print_time; });
        const std::set<size_t> shown(order.begin(), order.begin() + max_objects);
        std::vector<Object> kept;
        for (size_t i = 0; i < objects.size(); ++i)
            (shown.count(i) ? kept : others).emplace_back(std::move(objects[i]));
        objects = std::move(kept);
    }

    const bool grams = statistics.total_weight > 0.;
    auto make_line = [grams](const wxString& name, const PrintStatistics::Part& part) {
        PartLine line;
        line.name     = name;
        line.time     = time_text(part.normal_print_time);
        line.filament = filament_text(grams ? part.weight : 0., part.used_filament);
        if (grams && part.weight <= 0.)
            line.filament = "0.00";
        line.tooltip  = numbers_text(part.normal_print_time, part.weight, part.used_filament, part.cost);
        return line;
    };
    auto object_name = [](const Object& object) {
        const wxString name = from_u8(object.sum.name);
        return object.copies.size() == 1 ? name : wxString::Format("%d x ", int(object.copies.size())) + name;
    };

    std::vector<PartLine> lines;
    for (const Object& object : objects) {
        PartLine line = make_line(object_name(object), object.sum);
        line.tooltip  = line.name + ": " + line.tooltip;
        if (object.copies.size() > 1) {
            // Not a line for each of a hundred copies.
            const size_t max_copies = 20;
            for (size_t i = 0; i < std::min(object.copies.size(), max_copies); ++i) {
                const PrintStatistics::Part& copy = *object.copies[i];
                line.tooltip += "\n" + format_wxstr(_L("Copy %1%"), int(i + 1)) + ": " +
                    numbers_text(copy.normal_print_time, copy.weight, copy.used_filament, copy.cost);
            }
            if (object.copies.size() > max_copies)
                line.tooltip += "\n...";
        }
        lines.emplace_back(std::move(line));
    }
    if (!others.empty()) {
        PrintStatistics::Part sum;
        wxString              tooltip;
        for (const Object& object : others) {
            sum      = sum + object.sum;
            tooltip += "\n" + object_name(object) + ": " +
                numbers_text(object.sum.normal_print_time, object.sum.weight, object.sum.used_filament, object.sum.cost);
        }
        PartLine line = make_line(format_wxstr(_L("%1% other objects"), int(others.size())), sum);
        line.tooltip  = line.name + ": " + line.tooltip + tooltip;
        lines.emplace_back(std::move(line));
    }
    PartLine rest = make_line(_L("Everything else"), statistics.no_part);
    rest.tooltip  = _L("Skirt, brim, wipe tower, start and end G-code") + ": " + rest.tooltip;
    lines.emplace_back(std::move(rest));
    return lines;
}

} // namespace GUI
} // namespace Slic3r
