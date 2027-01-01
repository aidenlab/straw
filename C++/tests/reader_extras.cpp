// Normalization names before V9, whole stored blocks, and interrupted downloads.
#include "straw.h"
#include <algorithm>
#include <cassert>
#include <chrono>
#include <iostream>
#include <tuple>

using Cell = std::tuple<int32_t, int32_t, float>;

static void names(const std::string &path) {
    const auto found = getNormalizationsForFile(path);
    for (const char *name : {"NONE", "VC", "VC_SQRT", "KR"})
        assert(std::count(found.begin(), found.end(), name) == 1);
    assert(getFileInfo(path).normalizations == found);
}

static void blocks(const std::string &path, const std::string &a, const std::string &b) {
    const int32_t bin = 2500000;
    StrawPreparedQuery query(path, "observed", "NONE", a, b, "BP", bin);
    std::vector<Cell> whole, records;
    const auto numbers = query.rawBlocks(0, 100000, 0, 100000);
    assert(query.hasRawBlocks() && !numbers.empty());
    for (int32_t number : numbers)
        for (const auto &r : query.readRawBlock(number)) whole.emplace_back(r.binX, r.binY, r.counts);
    query.streamWindow(0, 300000000, 0, 300000000, [&](const contactRecord &r) {
        records.emplace_back(r.binX / bin, r.binY / bin, r.counts);
    });
    std::sort(whole.begin(), whole.end());
    std::sort(records.begin(), records.end());
    assert(!whole.empty() && whole == records);
    // A window takes every block that holds one of its bins, and no fewer.
    const Cell some = whole[whole.size() / 2];
    bool seen = false;
    for (int32_t number : query.rawBlocks(std::get<0>(some), std::get<0>(some), std::get<1>(some), std::get<1>(some)))
        for (const auto &r : query.readRawBlock(number)) seen |= Cell{r.binX, r.binY, r.counts} == some;
    assert(seen);
}

// The server sends a first byte and then nothing.
static void interrupt(const std::string &url, const std::string &v10) {
    const auto started = std::chrono::steady_clock::now();
    const auto waited = [&] {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    };
    for (const auto &read : std::vector<std::function<void()>>{
             [&] { getFileInfo(url); }, [&] { straw("observed", "NONE", url, "1", "1", "BP", 2500000); },
             [&] { std::vector<double> v; getExpectedVectorForFile(v10, "1", 1000, "NONE", v); }}) {
        const double begin = waited();
        setStrawInterruptCheck([&, begin] { return waited() - begin > 0.2; });
        bool interrupted = false;
        try {
            read();
        } catch (const StrawException &error) {
            interrupted = error.code() == StrawErrorCode::Interrupted;
        }
        setStrawInterruptCheck({});
        assert(interrupted && waited() - begin < 3);
    }
}

int main(int argc, char **argv) {
    if (argc == 4) {  // remote copy, stalled copy
        names(argv[1]);
        blocks(argv[1], "1", "2");
        interrupt(argv[2], argv[3]);
    } else {
        names(argv[1]);
        blocks(argv[1], "1", "1");
        blocks(argv[1], "1", "2");
        blocks(argv[1], "2", "1");
    }
    std::cout << "ok\n";
}
