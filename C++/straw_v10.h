#pragma once

#include "straw.h"
#include "norm_vectors.h"
#include <memory>

// The V10 wire format is independent of V6-V9. Keep its parser and query path
// out of straw.cpp. See hic-format/HiCFormatV10.md (consolidated specification).
namespace straw_v10 {

// Unlike contactRecord, this interface does not round integer counts to float.
struct Record {
    uint32_t binX, binY;
    uint64_t count = 0;
    float score = 0;
    bool isScore = false;
};
using Callback = std::function<void(const Record &)>;

bool isV10(const std::string &path);

struct AllOverview {
    uint32_t chromosomeIndex, finestResolution, sourceResolution, binCount;
    uint64_t groupFactor, effectiveResolution;
    uint32_t version = 1;
    uint64_t storageStride = 1, displayResolution = 0, coordinateScale = 0, syntheticLength = 0;
    std::vector<uint64_t> chromosomeLengths;
    std::vector<uint32_t> chromosomeIndices;
    std::vector<uint64_t> sourceOffsets, chromosomeBins;
};

class File {
  public:
    explicit File(const std::string &path);
    ~File();
    File(const File &) = delete;
    File &operator=(const File &) = delete;
    std::vector<chromosome> chromosomes() const;
    std::vector<int32_t> resolutions(const std::string &unit = "BP") const;
    // Subset of resolutions() that stores no matrix of its own and is instead
    // aggregated from a finer source resolution at query time.
    std::vector<int32_t> derivedResolutions(const std::string &unit = "BP") const;
    std::string genome() const;
    std::vector<std::string> normalizations() const;
    std::vector<std::pair<std::string, std::string>> attributes() const;
    // Optional scaled-All metadata. Queries still use ordinary synthetic BP
    // coordinates and finestResolution, with raw NONE normalization.
    bool allOverview(AllOverview &result) const;
    std::vector<StrawNormalizationVector> normalizationEntries();
    void streamNormalization(const StrawNormalizationVector &entry,
                             const std::function<void(uint32_t)> &consume);
    // True when the chromosome pair has a matrix descriptor at this unit and
    // resolution. An existing, legitimately empty matrix still returns true.
    bool hasMatrix(const std::string &chr1, const std::string &chr2,
                   const std::string &unit, int32_t resolution);
    // Coordinates are bin indices; end positions are exclusive. Raw counts
    // remain uint64_t, including during derived-resolution aggregation.
    void raw(const std::string &chr1, const std::string &chr2, const std::string &unit,
             int32_t resolution, uint64_t x0, uint64_t x1, uint64_t y0, uint64_t y1,
             const Callback &callback);
    // Exact raw query using straw-style chromosome:start:end locations.
    // Returned coordinates remain bin indices, as in raw().
    void streamRaw(const std::string &chr1loc, const std::string &chr2loc, const std::string &unit,
                   int32_t resolution, const Callback &callback);
    std::vector<double> normalization(const std::string &chr, const std::string &unit,
                                      int32_t resolution, const std::string &norm);
    std::vector<double> expected(const std::string &chr, const std::string &unit,
                                 int32_t resolution, const std::string &norm);
    // The stored curve itself, which expected() divides by a chromosome's scale.
    std::vector<double> genomeWideExpected(const std::string &unit, int32_t resolution,
                                           const std::string &norm);
    void stream(const std::string &matrixType, const std::string &norm, const std::string &chr1loc,
                const std::string &chr2loc, const std::string &unit, int32_t resolution,
                const StrawRecordCallback &callback);
    std::vector<std::vector<float>> matrix(const std::string &matrixType, const std::string &norm,
                                           const std::string &chr1loc, const std::string &chr2loc,
                                           const std::string &unit, int32_t resolution);
    int64_t countRecords(int32_t resolution, bool interOnly, bool printByChromosome = false);
    std::vector<std::pair<std::string, int64_t>> countRecordsByChromosome(int32_t resolution);

  private:
    struct Impl;
    std::unique_ptr<Impl> impl;
};

void readHeader(std::istream &input, int64_t &master, std::string &genome, int32_t &nChromosomes,
                int64_t &nvi, int64_t &nviLength, std::map<std::string, chromosome> &chromosomes);
} // namespace straw_v10
