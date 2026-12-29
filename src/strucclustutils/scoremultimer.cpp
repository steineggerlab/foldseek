#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "Util.h"
#include "LocalParameters.h"
#include "StructureUtil.h"
#include "Coordinate16.h"
#include "MultimerUtil.h"
#include "set"
#include "unordered_set"
#include "tmalign/basic_fun.h"
#include "FileUtil.h"
#include "LDDT.h"
#include <map>
#include <algorithm>
#include <array>
#include <atomic>
#include <memory>
#include <cstdint>
#include <unordered_map>

#ifdef OPENMP
#include <omp.h>
#endif
#define INTERFACE_THRESHOLD 8

// CA coordinates of one chain, read once per complex pair: x[len], y[len], z[len]
struct CaPool {
    unsigned int len = 0;
    std::vector<float> xyz;
};

template <typename T>
static void clearAndRelease(std::vector<T> &v) {
    // keep small buffers for reuse, but do not hold on to the memory of a huge complex pair
    if (v.capacity() > (1u << 16)) {
        std::vector<T>().swap(v);
    } else {
        v.clear();
    }
}

// carrying chainToChainAlignments from the same query and target complex
struct SearchResult {
    std::vector<unsigned int> qChainKeys;
    std::vector<unsigned int> dbChainKeys;
    unsigned int qResidueLen;
    unsigned int dbResidueLen;
    std::vector<ChainToChainAln> alnVec;
    std::vector<CaPool> qCa;
    std::vector<CaPool> dbCa;
    // matched residues of the alignments, one pool per thread that computed them
    std::vector<std::vector<unsigned int>> matchRuns;

    void standardize(int MonomerIncludeMode) {
        if (dbResidueLen == 0)
            alnVec.clear();

        if (MonomerIncludeMode == SKIP_MONOMERS && dbChainKeys.size() < MULTIPLE_CHAINED_COMPLEX)
            alnVec.clear();

        if (alnVec.empty())
            return;

        double length = alnVec.size();
        for (size_t i = 0; i < SIZE_OF_SUPERPOSITION_VECTOR; i++) {
            double mean = 0.0;
            double var = 0.0;
            for (auto &aln : alnVec) {
                mean += aln.superposition[i] / length;
            }
            for (auto &aln : alnVec) {
                var += std::pow(aln.superposition[i] - mean, 2) / length;
            }
            double sd = std::sqrt(var);
            double cv = (abs(mean) > TOO_SMALL_MEAN) ? sd / std::abs(mean) : sd;
            for (auto &aln : alnVec) {
                aln.superposition[i] = cv < TOO_SMALL_CV ? FILTERED_OUT : (aln.superposition[i] - mean) / sd;
            }
        }
    }

    void clear() {
        clearAndRelease(alnVec);
        for (size_t i = 0; i < matchRuns.size(); i++) {
            clearAndRelease(matchRuns[i]);
        }
        qCa.clear();
        dbCa.clear();
        qChainKeys.clear();
        dbChainKeys.clear();
    }
};

static inline float lddtDist2(const float *a, const float *b) {
    float D2 = 0;
    for (int i = 0; i < 3; i++) {
        D2 += (a[i] - b[i]) * (a[i] - b[i]);
    }
    return D2;
}

// lDDT of an alignment without gaps. Only looks at residue pairs in neighbouring grid cells, LDDTCalculator
// needs memory for all residue pairs.
static LDDTCalculator::LDDTScoreResult computeUngappedLddtSparse(unsigned int len, const float *qx, const float *qy, const float *qz,
                                                                  const float *tx, const float *ty, const float *tz) {
    std::vector<float> qBuf((size_t) len * 3), tBuf((size_t) len * 3);
    std::vector<float *> qRows(len), tRows(len);
    for (unsigned int i = 0; i < len; i++) {
        qBuf[i * 3] = qx[i]; qBuf[i * 3 + 1] = qy[i]; qBuf[i * 3 + 2] = qz[i];
        tBuf[i * 3] = tx[i]; tBuf[i * 3 + 1] = ty[i]; tBuf[i * 3 + 2] = tz[i];
        qRows[i] = &qBuf[i * 3];
        tRows[i] = &tBuf[i * 3];
    }
    float **queryCoordinates = qRows.data();
    LDDTCalculator::Grid grid(queryCoordinates, len);

    // The grid cell is as wide as the cutoff, so every pair within the cutoff lies in the same or an adjacent cell.
    // Each unordered pair is visited once: the same cell plus 13 of the 26 neighbours.
    const int DIR = 14;
    const int dx[DIR] = {0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0};
    const int dy[DIR] = {0, 1, 1, 1, 0, 0, 0, -1, -1, -1, 1, 1, 1, 0};
    const int dz[DIR] = {0, 1, 0, -1, 1, 0, -1, 1, 0, -1, 1, 0, -1, 1};
    std::vector<float> reduceScore(std::max(1u, len), 0.0f);
    std::vector<unsigned int> pairNum(len, 0);
    std::vector<char> visited(grid.box_index.size(), 0);
    for (unsigned int alignIdx = 0; alignIdx < len; alignIdx++) {
        std::tuple<int, int, int> boxCoord = grid.getGridCoordinates(qRows[alignIdx]);
        const size_t boxIdx = grid.getBoxIndex(boxCoord);
        if (visited[boxIdx]) {
            continue;
        }
        visited[boxIdx] = 1;
        std::pair<size_t, size_t> boxMembers = grid.box_index[boxIdx].second;
        for (size_t i = boxMembers.first; i < boxMembers.second; i++) {
            int q1 = grid.box[i].second;
            for (int dir = 0; dir < DIR; dir++) {
                std::tuple<int, int, int> key = std::make_tuple(std::get<0>(boxCoord) + dx[dir],
                                                                std::get<1>(boxCoord) + dy[dir],
                                                                std::get<2>(boxCoord) + dz[dir]);
                std::pair<size_t, size_t> primeMembers = grid.getBoxMemberRange(key);
                for (size_t i2 = (dir == 0) ? i + 1 : primeMembers.first; i2 < primeMembers.second; i2++) {
                    int q2 = grid.box[i2].second;
                    const float dist2 = lddtDist2(qRows[q1], qRows[q2]);
                    if (q1 == q2 || dist2 >= LDDTCalculator::CUTOFF_SQUARED) {
                        continue;
                    }
                    const float distance = sqrt(dist2);
                    const float distSub = sqrt(lddtDist2(tRows[q1], tRows[q2]));
                    float d_l = std::abs(distance - distSub);
                    float score = 0.25 * ((d_l < 0.5) + (d_l < 1.0) + (d_l < 2.0) + (d_l < 4.0));
                    reduceScore[q1] += score;
                    reduceScore[q2] += score;
                    pairNum[q1]++;
                    pairNum[q2]++;
                }
            }
        }
    }
    for (unsigned int idx = 0; idx < len; idx++) {
        reduceScore[idx] *= (pairNum[idx] != 0) ? 1.0f / pairNum[idx] : LDDTCalculator::INF;
    }
    return LDDTCalculator::LDDTScoreResult(reduceScore.data(), len);
}

// Alignment records are read up to this length
const size_t MAX_ALN_LINE_LEN = 1024;

static Matcher::result_t parseAlignmentLine(const char *line) {
    char lineBuffer[MAX_ALN_LINE_LEN];
    Util::getLine(line, SIZE_MAX, lineBuffer, MAX_ALN_LINE_LEN);
    return Matcher::parseAlignmentRecord(lineBuffer);
}

// compute complex tm score
// carrying final output lines
struct Assignment {
    Assignment() {}
    Assignment(unsigned int qLength, unsigned int dbLength): qResidueLength(qLength), dbResidueLength(dbLength), matches(0) {}
    unsigned int qResidueLength;
    unsigned int dbResidueLength;
    unsigned int matches;
    std::vector<float> qCaXVec;
    std::vector<float> qCaYVec;
    std::vector<float> qCaZVec;
    std::vector<float> dbCaXVec;
    std::vector<float> dbCaYVec;
    std::vector<float> dbCaZVec;
    std::vector<unsigned int> matchLenVec; 
    double qTmScore;
    double dbTmScore;
    std::string tString;
    std::string uString;
    std::string backtrace;
    resultToWrite_t assignmentResult;
    TMaligner::TMscoreResult tmResult;
    std::vector<resultToWriteWithKey_t> chainToChainResults;
    resultToWrite_t filterResult;
    unsigned int assignmentId;
    // set by the filter
    bool filterPassed = false;
    unsigned int filterTComplexId = 0;
    float filterAdjustAlnLen = 0;

    void appendChainToChainAln(const SearchResult &searchResult, const ChainToChainAln &aln) {
        const CaPool &q = searchResult.qCa[aln.qPool];
        const CaPool &t = searchResult.dbCa[aln.dbPool];
        const float *qCa = q.xyz.data();
        const float *dbCa = t.xyz.data();
        const unsigned int *runs = searchResult.matchRuns[aln.runPool].data() + aln.runStart;
        for (unsigned int k = 0; k < aln.runCount; k += 3) {
            const float *qRun = qCa + runs[k];
            const float *dbRun = dbCa + runs[k + 1];
            const size_t n = runs[k + 2];
            qCaXVec.insert(qCaXVec.end(), qRun, qRun + n);
            qCaYVec.insert(qCaYVec.end(), qRun + q.len, qRun + q.len + n);
            qCaZVec.insert(qCaZVec.end(), qRun + 2 * (size_t) q.len, qRun + 2 * (size_t) q.len + n);
            dbCaXVec.insert(dbCaXVec.end(), dbRun, dbRun + n);
            dbCaYVec.insert(dbCaYVec.end(), dbRun + t.len, dbRun + t.len + n);
            dbCaZVec.insert(dbCaZVec.end(), dbRun + 2 * (size_t) t.len, dbRun + 2 * (size_t) t.len + n);
        }
        matches += aln.matches;
        matchLenVec.push_back(aln.matches);
        char buffer[4096];
        const size_t len = Matcher::resultToBuffer(buffer, parseAlignmentLine(aln.line), true, true, false);
        chainToChainResults.emplace_back(aln.qChainKey, std::string(buffer, len - 1));
    }

    // the coordinates are only needed until the assignment is scored and filtered
    void releaseCoordinates() {
        std::vector<float>().swap(qCaXVec);
        std::vector<float>().swap(qCaYVec);
        std::vector<float>().swap(qCaZVec);
        std::vector<float>().swap(dbCaXVec);
        std::vector<float>().swap(dbCaYVec);
        std::vector<float>().swap(dbCaZVec);
        std::vector<unsigned int>().swap(matchLenVec);
        std::string().swap(backtrace);
    }

    bool getTmScore(TMaligner &tmAligner) {
        // for safety
        if (matches == 0) {
            return false;
        }
        backtrace = std::string(matches, 'M');
        unsigned int normLen = std::min(qResidueLength, dbResidueLength);
        tmAligner.initQuery(&qCaXVec[0], &qCaYVec[0], &qCaZVec[0], NULL, matches);
        tmResult = tmAligner.computeTMscore(&dbCaXVec[0], &dbCaYVec[0], &dbCaZVec[0],matches,0,0, backtrace,normLen);
        qTmScore = tmResult.tmscore * normLen / qResidueLength;
        dbTmScore = tmResult.tmscore * normLen / dbResidueLength;
        return true;
    }

    void updateResultToWriteLines() {
        char sep = ',';
        char tab = '\t';
        tString.append(std::to_string(tmResult.t[0]) + sep + std::to_string(tmResult.t[1]) + sep + std::to_string(tmResult.t[2]));
        uString.append(std::to_string(tmResult.u[0][0]) + sep + std::to_string(tmResult.u[0][1]) + sep + std::to_string(tmResult.u[0][2]) + sep);
        uString.append(std::to_string(tmResult.u[1][0]) + sep + std::to_string(tmResult.u[1][1]) + sep + std::to_string(tmResult.u[1][2]) + sep);
        uString.append(std::to_string(tmResult.u[2][0]) + sep + std::to_string(tmResult.u[2][1]) + sep + std::to_string(tmResult.u[2][2]));
        assignmentResult = tab + std::to_string(qTmScore) + tab + std::to_string(dbTmScore) + tab + uString + tab + tString;
        uString.clear();
        tString.clear();
    }
};

struct NeighborsWithDist {
    NeighborsWithDist(unsigned int neighbor, float dist) : neighbor(neighbor), dist(dist) {}
    unsigned int neighbor;
    float dist;
};

bool compareChainToChainAln(const ChainToChainAln &first, const ChainToChainAln &second) {
    if (first.qChainKey != second.qChainKey) {
        return first.qChainKey < second.qChainKey;
    }
    return first.dbChainKey < second.dbChainKey;
}

bool compareAssignment(const Assignment &first, const Assignment &second) {
    if (first.qTmScore > second.qTmScore)
        return true;
    if (first.qTmScore < second.qTmScore)
        return false;
    if (first.dbTmScore > second.dbTmScore)
        return true;
    if (first.dbTmScore < second.dbTmScore)
        return false;
    return false;
}

bool compareNeighborWithDist(const NeighborsWithDist &first, const NeighborsWithDist &second) {
    if (first.dist < second.dist)
        return true;
    if (first.dist > second.dist)
        return false;
    return false;
}

// Collects the output lines per query chain in one pass over the assignments.
// The lines of a query chain are in the order of the added assignments.
class QueryChainResults {
public:
    void reset(const std::vector<unsigned int> &qChainKeys) {
        keyToIdx.clear();
        for (size_t i = 0; i < qChainKeys.size(); i++) {
            keyToIdx.emplace(qChainKeys[i], i);
        }
        results.assign(qChainKeys.size(), resultToWrite_t());
        lastSeen.assign(qChainKeys.size(), 0);
        stamp = 0;
    }

    void add(const Assignment &assignment) {
        stamp++;
        suffix = "\t" + assignment.assignmentResult;
        if (!assignment.filterResult.empty()) {
            suffix.append("\t" + assignment.filterResult);
        }
        suffix.append("\t" + std::to_string(assignment.assignmentId) + "\n");
        for (size_t i = 0; i < assignment.chainToChainResults.size(); i++) {
            const resultToWriteWithKey_t &chainResult = assignment.chainToChainResults[i];
            const size_t idx = keyToIdx.at(chainResult.first);
            // only the first result of a query chain in an assignment is used
            if (lastSeen[idx] == stamp) {
                continue;
            }
            lastSeen[idx] = stamp;
            results[idx].append(chainResult.second);
            results[idx].append(suffix);
        }
    }

    // writes the lines of all query chains and frees them
    void write(const std::vector<unsigned int> &qChainKeys, DBWriter &resultWriter, unsigned int thread_idx) {
        for (size_t i = 0; i < qChainKeys.size(); i++) {
            resultWriter.writeData(results[i].c_str(), results[i].length(), qChainKeys[i], thread_idx);
            resultToWrite_t().swap(results[i]);
        }
    }

private:
    std::unordered_map<unsigned int, size_t> keyToIdx;
    std::vector<resultToWrite_t> results;
    std::vector<size_t> lastSeen;
    size_t stamp;
    std::string suffix;
};

class DBSCANCluster {
public:
    DBSCANCluster(SearchResult &searchResult, std::set<cluster_t> &finalClusters, float minCov) : searchResult(searchResult), finalClusters(finalClusters) {
        cLabel = 0;
        minimumClusterSize = std::ceil((float) searchResult.qChainKeys.size() * minCov);
        maximumClusterSize = std::min(searchResult.qChainKeys.size(), searchResult.dbChainKeys.size());
        maximumClusterNum = searchResult.alnVec.size() / maximumClusterSize;
        prevMaxClusterSize = 0;
        maxDist = FLT_MIN;
        minDist = FLT_MAX;
        learningRate = LEARNING_RATE;
    }

    bool getAlnClusters() {
        // if Query or Target is a Monomer Complex.
        if (std::min(searchResult.qChainKeys.size(), searchResult.dbChainKeys.size()) < MULTIPLE_CHAINED_COMPLEX)
            return earlyStopForMonomers();

        // rbh filter
        filterAlnsByRBH();
        fillDistMatrix();
        // To skip DBSCAN clustering when alignments are few enough.
        if (searchResult.alnVec.size() <= maximumClusterSize)
            return checkClusteringNecessity();

        return runDBSCAN();
    }

private:
    SearchResult &searchResult;
    float eps;
    float maxDist;
    float minDist;
    float learningRate;
    unsigned int cLabel;
    unsigned int maximumClusterNum;
    unsigned int prevMaxClusterSize;
    unsigned int currMaxClusterSize;
    unsigned int maximumClusterSize;
    unsigned int minimumClusterSize;
    std::vector<unsigned int> neighbors;
    std::vector<unsigned int> neighborsOfCurrNeighbor;
    std::unordered_set<unsigned int> foundNeighbors;
    std::vector<NeighborsWithDist> neighborsWithDist;
    std::unordered_set<unsigned int> qFoundChainKeys;
    std::unordered_set<unsigned int> dbFoundChainKeys;
    std::vector<float> distMatrix;
    std::vector<cluster_t> currClusters;
    std::set<cluster_t> &finalClusters;
    std::map<unsigned int, float> qBestTmScore;
    std::map<unsigned int, float> dbBestTmScore;

    bool earlyStopForMonomers() {
        if (minimumClusterSize >= MULTIPLE_CHAINED_COMPLEX)
            return finishDBSCAN();

        getSingleChainedCluster();
        return finishDBSCAN();
    }

    void getSingleChainedCluster() {
        finalClusters.clear();
        for (unsigned int alnIdx = 0; alnIdx < searchResult.alnVec.size(); alnIdx++ ) {
            neighbors = {alnIdx};
            finalClusters.insert(neighbors);
        }
    }

    bool runDBSCAN() {
        unsigned int neighborIdx;
        unsigned int neighborAlnIdx;
        while (eps < maxDist) {
            initializeAlnLabels();
            for (size_t centerAlnIdx = 0; centerAlnIdx < searchResult.alnVec.size(); centerAlnIdx++) {
                ChainToChainAln &centerAln = searchResult.alnVec[centerAlnIdx];
                if (centerAln.label != 0)
                    continue;

                getNeighbors(centerAlnIdx, neighbors);
                if (neighbors.size() < MIN_PTS)
                    continue;

                centerAln.label = ++cLabel;
                foundNeighbors.clear();
                foundNeighbors.insert(neighbors.begin(), neighbors.end());
                neighborIdx = 0;
                while (neighborIdx < neighbors.size()) {
                    neighborAlnIdx = neighbors[neighborIdx++];
                    if (centerAlnIdx == neighborAlnIdx)
                        continue;

                    ChainToChainAln &neighborAln = searchResult.alnVec[neighborAlnIdx];
                    neighborAln.label = cLabel;
                    getNeighbors(neighborAlnIdx, neighborsOfCurrNeighbor);
                    if (neighborsOfCurrNeighbor.size() < MIN_PTS)
                        continue;

                    for (auto neighbor : neighborsOfCurrNeighbor) {
                        if (foundNeighbors.insert(neighbor).second)
                            neighbors.emplace_back(neighbor);
                    }
                }
                if (neighbors.size() > maximumClusterSize || checkChainRedundancy())
                    getNearestNeighbors(centerAlnIdx);

                // too small cluster
                if (neighbors.size() < currMaxClusterSize)
                    continue;

                // new Biggest cluster
                if (neighbors.size() > currMaxClusterSize) {
                    currMaxClusterSize = neighbors.size();
                    currClusters.clear();
                }
                SORT_SERIAL(neighbors.begin(), neighbors.end());
                currClusters.emplace_back(neighbors);
            }

            if (!finalClusters.empty() && currClusters.empty())
                return finishDBSCAN();

            if (currMaxClusterSize < prevMaxClusterSize)
                return finishDBSCAN();

            if (currMaxClusterSize > prevMaxClusterSize) {
                finalClusters.clear();
                prevMaxClusterSize = currMaxClusterSize;
            }

            if (currMaxClusterSize >= minimumClusterSize)
                finalClusters.insert(currClusters.begin(), currClusters.end());

            if (currMaxClusterSize == maximumClusterSize && finalClusters.size() == maximumClusterNum)
                return finishDBSCAN();

            eps += learningRate;
        }

        if (minimumClusterSize < MULTIPLE_CHAINED_COMPLEX && prevMaxClusterSize < MULTIPLE_CHAINED_COMPLEX)
            getSingleChainedCluster();

        return finishDBSCAN();
    }

    size_t getDistMatrixIndex(size_t i, size_t j) const {
            if (i > j) std::swap(i, j); // Ensure i <= j for symmetry
            size_t n = searchResult.alnVec.size();
            return (2 * n *i - i - i * i) / 2 + j - i - 1;
    }

    void fillDistMatrix() {
        size_t size = searchResult.alnVec.size();
        float dist;
        distMatrix.resize(size * (size - 1) / 2, 0.0f);
        for (size_t i = 0; i < searchResult.alnVec.size(); i++) {
            const ChainToChainAln &prevAln = searchResult.alnVec[i];
            for (size_t j = i + 1; j < searchResult.alnVec.size(); j++) {
                const ChainToChainAln &currAln = searchResult.alnVec[j];
                dist = prevAln.getDistance(currAln);
                maxDist = std::max(maxDist, dist);
                minDist = std::min(minDist, dist);
                distMatrix[getDistMatrixIndex(i, j)] = dist;
            }
        }
        eps = minDist;
    }

    void getNeighbors(size_t centerIdx, std::vector<unsigned int> &neighborVec) const {
        neighborVec.clear();
        neighborVec.emplace_back(centerIdx);
        for (size_t neighborIdx = 0; neighborIdx < searchResult.alnVec.size(); neighborIdx++) {

            if (neighborIdx == centerIdx)
                continue;

            if (distMatrix[getDistMatrixIndex(centerIdx, neighborIdx)] >= eps)
                continue;

            neighborVec.emplace_back(neighborIdx);
        }
    }

    void initializeAlnLabels() {
        for (auto &aln : searchResult.alnVec) {
            aln.label = INITIALIZED_LABEL;
        }
        cLabel = INITIALIZED_LABEL;
        currMaxClusterSize = 0;
        currClusters.clear();
    }

    bool checkChainRedundancy() {
        qFoundChainKeys.clear();
        dbFoundChainKeys.clear();

        for (auto neighborIdx : neighbors) {
            if (!qFoundChainKeys.insert(searchResult.alnVec[neighborIdx].qChainKey).second)
                return true;

            if (!dbFoundChainKeys.insert(searchResult.alnVec[neighborIdx].dbChainKey).second)
                return true;
        }
        return false;
    }

    bool checkClusteringNecessity() {
        // Too few alns => do nothing and finish it
        if (searchResult.alnVec.size() < minimumClusterSize)
            return finishDBSCAN();
        // All alns as a cluster
        for (size_t alnIdx=0; alnIdx<searchResult.alnVec.size(); alnIdx++) {
            neighbors.emplace_back(alnIdx);
        }
        // Redundant chains => DBSCAN clustering
        if (checkChainRedundancy()) {
            neighbors.clear();
            return runDBSCAN();
        }
        // Already good => finish it without clustering
        finalClusters.insert(neighbors);
        return finishDBSCAN();
    }

    bool finishDBSCAN() {
        initializeAlnLabels();
        neighbors.clear();
        neighborsOfCurrNeighbor.clear();
        neighborsWithDist.clear();
        qBestTmScore.clear();
        dbBestTmScore.clear();
        qFoundChainKeys.clear();
        dbFoundChainKeys.clear();
        distMatrix.clear();
        return !finalClusters.empty();
    }

    void filterAlnsByRBH() {
        qBestTmScore.clear();
        dbBestTmScore.clear();
        qFoundChainKeys.clear();
        dbFoundChainKeys.clear();
        for (auto qChainKey: searchResult.qChainKeys) {
            qBestTmScore.insert({qChainKey, FLT_MIN});
        }
        for (auto dbChainKey: searchResult.dbChainKeys) {
            dbBestTmScore.insert({dbChainKey, FLT_MIN});
        }
        for (auto &aln: searchResult.alnVec) {
            unsigned int qKey = aln.qChainKey;
            unsigned int dbKey = aln.dbChainKey;
            float tmScore = aln.tmScore;
            qBestTmScore[qKey] = std::max(tmScore, qBestTmScore[qKey]);
            dbBestTmScore[dbKey] = std::max(tmScore, dbBestTmScore[dbKey]);
        }
        size_t alnIdx = 0;
        while (alnIdx < searchResult.alnVec.size()) {
            unsigned int qKey = searchResult.alnVec[alnIdx].qChainKey;
            unsigned int dbKey = searchResult.alnVec[alnIdx].dbChainKey;
            float tmScore = searchResult.alnVec[alnIdx].tmScore;
            if (tmScore < std::max(qBestTmScore[qKey], dbBestTmScore[dbKey]) * TM_SCORE_MARGIN) {
                searchResult.alnVec.erase(searchResult.alnVec.begin() + alnIdx);
                continue;
            }
            qFoundChainKeys.insert(qKey);
            dbFoundChainKeys.insert(dbKey);
            alnIdx++;
        }

        if (std::min(qFoundChainKeys.size(), dbFoundChainKeys.size()) < minimumClusterSize)
            searchResult.alnVec.clear();
    }

    void getNearestNeighbors(unsigned int centerIdx) {
        qFoundChainKeys.clear();
        dbFoundChainKeys.clear();
        neighborsWithDist.clear();
        neighborsWithDist.emplace_back(centerIdx, 0.0);
        for (auto neighborIdx: neighbors) {
            if (neighborIdx == centerIdx)
                continue;
            neighborsWithDist.emplace_back(neighborIdx, distMatrix[getDistMatrixIndex(centerIdx, neighborIdx)]);
        }
        SORT_SERIAL(neighborsWithDist.begin(), neighborsWithDist.end(), compareNeighborWithDist);
        neighbors.clear();
        for (auto neighborWithDist : neighborsWithDist) {
            if (!qFoundChainKeys.insert(searchResult.alnVec[neighborWithDist.neighbor].qChainKey).second)
                break;
            if (!dbFoundChainKeys.insert(searchResult.alnVec[neighborWithDist.neighbor].dbChainKey).second)
                break;
            neighbors.emplace_back(neighborWithDist.neighbor);
        }
    }
};

// One record of the alignment database, with the index of its query chain in the query complex
struct AlnLine {
    const char *line;
    unsigned int qIdx;
    unsigned int dbChainKey;
};

// The alignment records of one query complex, grouped by target complex. The records are not
// copied, they are read from the memory mapped alignment database when they are needed.
class QueryComplexLines {
public:
    QueryComplexLines(DBReader<unsigned int> &alnDbr, const std::vector<unsigned int> &dbChainKeyToSlot, size_t dbComplexNum, unsigned int thread_idx)
        : alnDbr(alnDbr), dbChainKeyToSlot(dbChainKeyToSlot), thread_idx(thread_idx), slotCount(dbComplexNum, 0) {}

    void read(const std::vector<unsigned int> &qChainKeys) {
        clear();
        // the entries point into the strings, they must not move
        decompressed.reserve(qChainKeys.size());
        std::vector<const char *> entries(qChainKeys.size(), NULL);
        for (size_t qIdx = 0; qIdx < qChainKeys.size(); qIdx++) {
            const unsigned int id = alnDbr.getId(qChainKeys[qIdx]);
            if (id == NOT_AVAILABLE_CHAIN_KEY) {
                continue;
            }
            entries[qIdx] = alnDbr.getData(id, thread_idx);
            if (alnDbr.isCompressed()) {
                // the reader reuses its decompression buffer
                decompressed.emplace_back(entries[qIdx]);
                entries[qIdx] = decompressed.back().c_str();
            }
        }
        // count the records per target complex, then fill them in
        forEachLine(entries, [&](const AlnLine &, unsigned int slot) {
            if (slotCount[slot]++ == 0) {
                slots.push_back(slot);
            }
        });
        SORT_SERIAL(slots.begin(), slots.end());
        starts.assign(1, 0);
        for (size_t i = 0; i < slots.size(); i++) {
            const size_t start = starts.back();
            starts.push_back(start + slotCount[slots[i]]);
            slotCount[slots[i]] = start;
        }
        lines.resize(starts.back());
        forEachLine(entries, [&](const AlnLine &line, unsigned int slot) {
            lines[slotCount[slot]++] = line;
        });
        for (size_t i = 0; i < slots.size(); i++) {
            slotCount[slots[i]] = 0;
        }
    }

    void clear() {
        clearAndRelease(lines);
        slots.clear();
        starts.clear();
        decompressed.clear();
    }

    bool empty() const {
        return lines.empty();
    }

    // number of target complexes with alignments
    size_t size() const {
        return slots.size();
    }

    unsigned int getDbComplexSlot(size_t i) const {
        return slots[i];
    }

    // the records of the i-th target complex, in the order of the query chains
    const AlnLine *begin(size_t i) const {
        return lines.data() + starts[i];
    }

    const AlnLine *end(size_t i) const {
        return lines.data() + starts[i + 1];
    }

private:
    DBReader<unsigned int> &alnDbr;
    const std::vector<unsigned int> &dbChainKeyToSlot;
    const unsigned int thread_idx;
    std::vector<AlnLine> lines;
    std::vector<unsigned int> slots;
    std::vector<size_t> starts;
    std::vector<size_t> slotCount;
    std::vector<std::string> decompressed;

    template <typename F>
    void forEachLine(const std::vector<const char *> &entries, F &&f) const {
        for (size_t qIdx = 0; qIdx < entries.size(); qIdx++) {
            const char *data = entries[qIdx];
            while (data != NULL && *data != '\0') {
                const AlnLine line = {data, (unsigned int) qIdx, Util::fast_atoi<unsigned int>(data)};
                if (line.dbChainKey < dbChainKeyToSlot.size() && dbChainKeyToSlot[line.dbChainKey] != NOT_AVAILABLE_CHAIN_KEY) {
                    f(line, dbChainKeyToSlot[line.dbChainKey]);
                }
                data = strchr(data, '\n');
                if (data != NULL) {
                    data++;
                }
            }
        }
    }
};

// Threads that have no query complex left to work on. The others claim them for nested loops, so there
// are never more running threads than --threads.
static std::atomic<int> spareThreads(0);

static int claimSpareThreads(int want) {
    int avail = spareThreads.load();
    while (want > 0 && avail > 0) {
        const int take = std::min(want, avail);
        if (spareThreads.compare_exchange_weak(avail, avail - take)) {
            return take;
        }
    }
    return 0;
}

static void releaseSpareThreads(int n) {
    if (n > 0) {
        spareThreads += n;
    }
}

// TMscore8_search_standard searches alignments of at least this length in OpenMP tasks
const unsigned int MIN_MATCHES_FOR_HELPERS = 16384;

class ComplexScorer {
public:
    ComplexScorer(IndexReader *q3diDbr, IndexReader *t3diDbr, DBReader<unsigned int> *qCaDbr, DBReader<unsigned int> *tCaDbr, unsigned int thread_idx, float minAssignedChainsRatio, int monomerIncludeMode, int threads)
        : q3diDbr(q3diDbr), t3diDbr(t3diDbr), qCaDbr(qCaDbr), tCaDbr(tCaDbr), thread_idx(thread_idx), minAssignedChainsRatio(minAssignedChainsRatio), monomerIncludeMode(monomerIncludeMode), threads(threads) {
        maxChainLen = std::max(q3diDbr->sequenceReader->getMaxSeqLen()+1, t3diDbr->sequenceReader->getMaxSeqLen()+1);
        maxResLen = maxChainLen * 2;
        prepareAligners(1);
    }

    // computes the superpositions of the alignments [begin, end) between a query and a target complex
    void getSearchResult(const std::vector<unsigned int> &qChainKeys, const std::vector<unsigned int> &dbChainKeys, const AlnLine *begin, const AlnLine *end, SearchResult &searchResult) {
        const unsigned int qResLen = getResidueLength(q3diDbr, qChainKeys);
        const unsigned int dbResLen = getResidueLength(t3diDbr, dbChainKeys);
        if (qResLen == 0 || dbResLen == 0) {
            return;
        }
        // every query chain needs an alignment to the target complex
        size_t alignedChains = 0;
        for (const AlnLine *line = begin; line != end; ++line) {
            alignedChains += (line == begin || line->qIdx != (line - 1)->qIdx);
        }
        if (alignedChains != qChainKeys.size()) {
            return;
        }

        std::vector<std::pair<unsigned int, unsigned int>> dbKeyToIdx(dbChainKeys.size());
        for (size_t dbIdx = 0; dbIdx < dbChainKeys.size(); dbIdx++) {
            dbKeyToIdx[dbIdx] = std::make_pair(dbChainKeys[dbIdx], (unsigned int) dbIdx);
        }
        std::sort(dbKeyToIdx.begin(), dbKeyToIdx.end());
        auto getDbIdx = [&dbKeyToIdx](unsigned int dbChainKey) {
            return std::lower_bound(dbKeyToIdx.begin(), dbKeyToIdx.end(), std::make_pair(dbChainKey, 0u))->second;
        };
        // read the coordinates of every aligned chain once
        searchResult.qCa.resize(qChainKeys.size());
        searchResult.dbCa.resize(dbChainKeys.size());
        for (const AlnLine *line = begin; line != end; ++line) {
            CaPool &qCa = searchResult.qCa[line->qIdx];
            CaPool &dbCa = searchResult.dbCa[getDbIdx(line->dbChainKey)];
            if (qCa.xyz.empty()) {
                readCa(qCaDbr, qChainKeys[line->qIdx], parseAlignmentLine(line->line).qLen, qCa);
            }
            if (dbCa.xyz.empty()) {
                readCa(tCaDbr, line->dbChainKey, parseAlignmentLine(line->line).dbLen, dbCa);
            }
        }

        std::vector<ChainToChainAln> &alns = searchResult.alnVec;
        alns.resize(end - begin);
        const int extra = claimSpareThreads((int) std::min((size_t) threads, alns.size()) - 1);
        prepareAligners(1 + extra);
        if (searchResult.matchRuns.size() < (size_t) (1 + extra)) {
            searchResult.matchRuns.resize(1 + extra);
        }
#pragma omp parallel num_threads(1 + extra) if (extra > 0)
        {
            unsigned int workerIdx = 0;
#ifdef OPENMP
            workerIdx = extra > 0 ? omp_get_thread_num() : 0;
#endif
            TMaligner &aligner = *aligners[workerIdx];
            std::vector<unsigned int> &runs = searchResult.matchRuns[workerIdx];
            unsigned int currQIdx = UINT_MAX;
#pragma omp for schedule(dynamic, 16)
            for (size_t i = 0; i < alns.size(); i++) {
                const AlnLine &line = begin[i];
                ChainToChainAln &aln = alns[i];
                aln.matches = 0;
                const Matcher::result_t res = parseAlignmentLine(line.line);
                // alignments without a backtrace can not be used
                if (res.backtrace.empty()) {
                    continue;
                }
                aln.line = line.line;
                aln.qChainKey = qChainKeys[line.qIdx];
                aln.dbChainKey = line.dbChainKey;
                aln.qPool = line.qIdx;
                aln.dbPool = getDbIdx(line.dbChainKey);
                aln.label = INITIALIZED_LABEL;
                float *qCa = searchResult.qCa[aln.qPool].xyz.data();
                float *dbCa = searchResult.dbCa[aln.dbPool].xyz.data();
                if (currQIdx != line.qIdx) {
                    aligner.initQuery(qCa, &qCa[res.qLen], &qCa[res.qLen * 2], NULL, res.qLen);
                    currQIdx = line.qIdx;
                }
                const TMaligner::TMscoreResult tmResult = aligner.computeTMscore(dbCa, &dbCa[res.dbLen], &dbCa[res.dbLen * 2], res.dbLen, res.qStartPos, res.dbStartPos, res.backtrace, res.qLen);
                aln.tmScore = (float) tmResult.tmscore;
                for (int k = 0; k < 9; k++) {
                    aln.superposition[k] = tmResult.u[k / 3][k % 3];
                }
                for (int k = 0; k < 3; k++) {
                    aln.superposition[9 + k] = tmResult.t[k];
                }
                aln.runPool = workerIdx;
                aln.runStart = runs.size();
                aln.matches = appendMatchRuns(res, runs);
                aln.runCount = (unsigned int) (runs.size() - aln.runStart);
            }
        }
        releaseSpareThreads(extra);

        alns.erase(std::remove_if(alns.begin(), alns.end(), [](const ChainToChainAln &aln) { return aln.matches == 0; }), alns.end());
        // only the first alignment between two chains is used
        std::stable_sort(alns.begin(), alns.end(), compareChainToChainAln);
        alns.erase(std::unique(alns.begin(), alns.end(), [](const ChainToChainAln &a, const ChainToChainAln &b) {
            return a.qChainKey == b.qChainKey && a.dbChainKey == b.dbChainKey;
        }), alns.end());
        searchResult.qChainKeys = qChainKeys;
        searchResult.dbChainKeys = dbChainKeys;
        searchResult.qResidueLen = qResLen;
        searchResult.dbResidueLen = dbResLen;
        searchResult.standardize(monomerIncludeMode);
    }

    void getAssignments(SearchResult &searchResult, std::vector<Assignment> &assignments, bool keepCoordinates) {
        // an assignment can not match more residues than the smaller complex has
        maxResLen = std::max(maxResLen, std::min(searchResult.qResidueLen, searchResult.dbResidueLen) + maxChainLen);
        finalClusters.clear();
        DBSCANCluster dbscanCluster(searchResult, finalClusters, minAssignedChainsRatio);
        if (!dbscanCluster.getAlnClusters()) {
            finalClusters.clear();
            return;
        }
        std::vector<const cluster_t *> clusters;
        for (const cluster_t &cluster : finalClusters) {
            clusters.push_back(&cluster);
        }
        std::vector<Assignment> results(clusters.size());
        std::vector<char> scored(clusters.size(), 0);
        const int extra = claimSpareThreads((int) std::min((size_t) threads, clusters.size()) - 1);
        prepareAligners(1 + extra);
#pragma omp parallel num_threads(1 + extra) if (extra > 0)
        {
            unsigned int workerIdx = 0;
#ifdef OPENMP
            workerIdx = extra > 0 ? omp_get_thread_num() : 0;
#endif
            TMaligner &aligner = *aligners[workerIdx];
#pragma omp for schedule(dynamic, 1)
            for (size_t i = 0; i < clusters.size(); i++) {
                Assignment &assignment = results[i];
                assignment = Assignment(searchResult.qResidueLen, searchResult.dbResidueLen);
                for (auto alnIdx : *clusters[i]) {
                    assignment.appendChainToChainAln(searchResult, searchResult.alnVec[alnIdx]);
                }
                // idle threads help with the TM-score of a long alignment, keep others from claiming them meanwhile
                const int helpers = (extra == 0 && assignment.matches >= MIN_MATCHES_FOR_HELPERS) ? claimSpareThreads(threads - 1) : 0;
                // matches==0 ? skip
                scored[i] = assignment.getTmScore(aligner);
                releaseSpareThreads(helpers);
                if (!scored[i]) {
                    continue;
                }
                assignment.updateResultToWriteLines();
                if (!keepCoordinates) {
                    assignment.releaseCoordinates();
                }
            }
        }
        releaseSpareThreads(extra);
        for (size_t i = 0; i < clusters.size(); i++) {
            if (scored[i]) {
                assignments.emplace_back(std::move(results[i]));
            }
        }
        finalClusters.clear();
    }

private:
    IndexReader *q3diDbr;
    IndexReader *t3diDbr;
    DBReader<unsigned int> *qCaDbr;
    DBReader<unsigned int> *tCaDbr;
    const unsigned int thread_idx;
    const float minAssignedChainsRatio;
    const int monomerIncludeMode;
    const int threads;
    // the first one belongs to this thread, the others to the spare threads it claims
    std::vector<std::unique_ptr<TMaligner>> aligners;
    unsigned int alignerLen = 0;
    unsigned int maxChainLen;
    unsigned int maxResLen;
    Coordinate16 caCoords;
    std::set<cluster_t> finalClusters;

    void prepareAligners(size_t count) {
        if (alignerLen < maxResLen) {
            aligners.clear();
            alignerLen = maxResLen;
        }
        while (aligners.size() < count) {
            aligners.emplace_back(new TMaligner(alignerLen, false, true, false));
        }
    }

    static unsigned int getResidueLength(IndexReader *dbr, const std::vector<unsigned int> &chainKeys) {
        unsigned int residueLen = 0;
        for (auto chainKey: chainKeys) {
            const unsigned int id = dbr->sequenceReader->getId(chainKey);
            // Not accessible
            if (id == NOT_AVAILABLE_CHAIN_KEY)
                return 0;

            residueLen += dbr->sequenceReader->getSeqLen(id);
        }
        return residueLen;
    }

    void readCa(DBReader<unsigned int> *caDbr, unsigned int chainKey, unsigned int len, CaPool &pool) {
        const size_t id = caDbr->getId(chainKey);
        const float *coords = caCoords.read(caDbr->getData(id, thread_idx), len, caDbr->getEntryLen(id));
        pool.len = len;
        pool.xyz.assign(coords, coords + (size_t) len * 3);
    }

    // appends the (qPos, dbPos, length) triples of the consecutive matches, returns the number of matches
    static unsigned int appendMatchRuns(const Matcher::result_t &res, std::vector<unsigned int> &runs) {
        unsigned int matches = 0;
        unsigned int qPos = res.qStartPos;
        unsigned int dbPos = res.dbStartPos;
        bool inRun = false;
        for (size_t i = 0; i < res.backtrace.size(); i++) {
            const char state = res.backtrace[i];
            if (state == 'M') {
                if (inRun == false) {
                    runs.push_back(qPos);
                    runs.push_back(dbPos);
                    runs.push_back(0);
                }
                runs.back()++;
                matches++;
            }
            inRun = state == 'M';
            qPos += (state == 'M' || state == 'I');
            dbPos += (state == 'M' || state == 'D');
        }
        return matches;
    }
};

class ComplexFilter {
public:
    ComplexFilter(
        const std::vector<unsigned int> &qChainKeys,
        IndexReader *qDbr,
        DBReader<unsigned int> *qStructDbr,
        LocalParameters &par,
        unsigned int thread_idx
    )
        : qChainKeys_(qChainKeys),
          qDbr_(qDbr),
          qStructDbr_(qStructDbr),
          par_(par),
          thread_idx(thread_idx)
    {
        qInterfaceVec_.resize(qChainKeys_.size());
    }

    void computeInterfaceRegion()
    {
        const float d2 = INTERFACE_THRESHOLD * INTERFACE_THRESHOLD;
        // a bit wider than the threshold, so residues in contact are in the same or in neighbouring cells
        const float cellSize = INTERFACE_THRESHOLD + 1.0f;
        const int64_t cellOffset = 1 << 20;
        struct Residue {
            // x, y and z of the grid cell in 21 bits each
            int64_t cell;
            unsigned int chain;
            unsigned int res;
            float x, y, z;
        };
        size_t residueNum = 0;
        for (const unsigned int chainKey : qChainKeys_) {
            residueNum += qDbr_->sequenceReader->getSeqLen(qDbr_->sequenceReader->getId(chainKey));
        }
        std::vector<Residue> residues;
        residues.reserve(residueNum);
        Coordinate16 coords;
        for (size_t chainIdx = 0; chainIdx < qChainKeys_.size(); chainIdx++) {
            const unsigned int chainKey = qChainKeys_[chainIdx];
            qChainKeyTochainIdx_[chainKey] = chainIdx;
            const unsigned int chainDbId = qDbr_->sequenceReader->getId(chainKey);
            const size_t chainLen = qDbr_->sequenceReader->getSeqLen(chainDbId);
            const float *ca = coords.read(qStructDbr_->getData(chainDbId, thread_idx), chainLen, qStructDbr_->getEntryLen(chainDbId));
            for (size_t res = 0; res < chainLen; res++) {
                const float x = ca[res], y = ca[chainLen + res], z = ca[2 * chainLen + res];
                int64_t cell = 0;
                for (const float v : {x, y, z}) {
                    cell = (cell << 21) + (int64_t) std::floor(v / cellSize) + cellOffset;
                }
                residues.push_back({cell, (unsigned int) chainIdx, (unsigned int) res, x, y, z});
            }
        }
        std::sort(residues.begin(), residues.end(), [](const Residue &a, const Residue &b) { return a.cell < b.cell; });
        // (chain, other chain, residue) of the contacts
        std::vector<std::array<unsigned int, 3>> contacts;
        typedef std::vector<Residue>::const_iterator ResidueIt;
        for (ResidueIt begin = residues.begin(), end; begin != residues.end(); begin = end) {
            end = std::find_if(begin, residues.cend(), [begin](const Residue &r) { return r.cell != begin->cell; });
            for (int64_t dx = -1; dx <= 1; dx++) {
                for (int64_t dy = -1; dy <= 1; dy++) {
                    // the three neighbouring cells in z are consecutive
                    const int64_t middle = begin->cell + dx * (1LL << 42) + dy * (1LL << 21);
                    ResidueIt other = std::lower_bound(residues.cbegin(), residues.cend(), middle - 1, [](const Residue &r, int64_t cell) { return r.cell < cell; });
                    for (; other != residues.end() && other->cell <= middle + 1; ++other) {
                        for (ResidueIt r = begin; r != end; ++r) {
                            if (r->chain != other->chain && BasicFunction::dist(r->x, r->y, r->z, other->x, other->y, other->z) < d2) {
                                contacts.push_back({{r->chain, other->chain, r->res}});
                            }
                        }
                    }
                }
            }
        }
        // the residues of a chain are grouped by the other chain, the lDDT below depends on this order
        std::sort(contacts.begin(), contacts.end());
        contacts.erase(std::unique(contacts.begin(), contacts.end()), contacts.end());
        for (const std::array<unsigned int, 3> &contact : contacts) {
            qInterfaceVec_[contact[0]].push_back(contact[2]);
        }
    }
    // sets filterPassed, and filterResult, filterTComplexId and filterAdjustAlnLen if the assignment passes
    void filterAssignment(
        Assignment &assignment,
        chainKeyToComplexId_t &dbChainKeyToComplexIdMap,
        complexIdToChainKeys_t &dbComplexIdToChainKeysMap
    ) 
    {
        unsigned int tComplexId = 0;
        unsigned int qalnlen = 0;
        unsigned int talnlen = 0;
        float adjustAlnLen = 0;
        assignment.filterPassed = false;
        assignment.filterResult.clear();
        size_t alnChainNum = assignment.chainToChainResults.size();

        std::vector<int> qChainLengths(alnChainNum);
        std::vector<int> dbChainLengths(alnChainNum);
        std::vector<std::string> backtraceVec(alnChainNum);
        std::vector<int> qStartPosVec(alnChainNum);
        std::vector<int> dbStartPosVec(alnChainNum);
        std::vector<float> qTMscores(alnChainNum);
        std::vector<float> dbTMscores(alnChainNum);
        std::vector<size_t> qidxToqChainKey(alnChainNum);
        std::string uString, tString;

        if (alnChainNum < (size_t)par_.minAlignedChains)
            return;

        unsigned int dbChainNum = 0;

        for (size_t i = 0; i < alnChainNum; i++) {

            const unsigned int &qKey = assignment.chainToChainResults[i].first;
            std::string resultToWrite = assignment.chainToChainResults[i].second+"\t"+assignment.assignmentResult+"\t0";
            const char* data = resultToWrite.c_str();

            Matcher::result_t res;
            ComplexDataHandler retComplex = parseScoreComplexResult(data, res);

            unsigned int tChainKey = res.dbKey;
            tComplexId = dbChainKeyToComplexIdMap.at(tChainKey);

            qalnlen += abs(res.qEndPos - res.qStartPos) + 1;
            talnlen += abs(res.dbEndPos - res.dbStartPos) + 1;

            qChainLengths[i] = res.qLen;
            dbChainLengths[i] = res.dbLen;
            backtraceVec[i] = res.backtrace;
            qStartPosVec[i] = res.qStartPos;
            dbStartPosVec[i] = res.dbStartPos;

            uString = retComplex.uString;
            tString = retComplex.tString;

            dbChainNum = dbComplexIdToChainKeysMap.at(tComplexId).size();
            qidxToqChainKey[i] = qKey;
        }

        // check if multimer tm matches the threshold parameter
        if (par_.covMode == Parameters::COV_MODE_BIDIRECTIONAL && (assignment.qTmScore < par_.filtMultTmThr || assignment.dbTmScore < par_.filtMultTmThr)) {
            return;
        } else if (par_.covMode == Parameters::COV_MODE_TARGET && assignment.dbTmScore < par_.filtMultTmThr) {
            return;
        } else if (par_.covMode == Parameters::COV_MODE_QUERY && assignment.qTmScore < par_.filtMultTmThr) {
            return;
        }

        // check if multimer coverage matches the threshold parameter
        float qCov = static_cast<float>(qalnlen)/static_cast<float>(assignment.qResidueLength);
        float tCov = static_cast<float>(talnlen)/static_cast<float>(assignment.dbResidueLength);
        if (par_.covMode == Parameters::COV_MODE_BIDIRECTIONAL) {
            adjustAlnLen = (qCov+tCov)/2;
        } else if (par_.covMode == Parameters::COV_MODE_TARGET) {
            adjustAlnLen = tCov;
        } else if (par_.covMode == Parameters::COV_MODE_QUERY) {
            adjustAlnLen = qCov;
        }
        if(! Util::hasCoverage(par_.covThr, par_.covMode, qCov, tCov)){
            return;
        }
        // chain by chain tmscore
        unsigned int matchLen = 0;
        for (unsigned int qidx = 0; qidx < alnChainNum; qidx++) {
            unsigned int qmatchLen = assignment.matchLenVec[qidx];
            Coordinates tmt(qmatchLen), tchain(qmatchLen);
            for (unsigned int residx = matchLen; residx< qmatchLen + matchLen; residx++) {
                tchain.x[residx - matchLen] = assignment.dbCaXVec[residx];
                tchain.y[residx - matchLen] = assignment.dbCaYVec[residx];
                tchain.z[residx - matchLen] = assignment.dbCaZVec[residx];
            }
            // fill t and u
            float t[3];
            float u[3][3];
            std::string tmp;
            int ti = 0;
            const int tlen = static_cast<int>(tString.size());
            for (int k=0; k<tlen; k++) {
                if (k ==tlen-1) {
                    t[ti] = std::stof(tmp);
                } else if (tString[k] == ',') {
                    t[ti] = std::stof(tmp);
                    tmp.clear();
                    ti++;
                } else {
                    tmp.push_back(tString[k]);
                }
            }
            std::string tmp2;
            int ui = 0;
            int uj = 0;
            const int ulen = static_cast<int>(uString.size());
            for (int k=0; k < ulen; k++) {
                if (k==ulen-1) {
                    u[ui][uj] = std::stof(tmp2);
                } else if (uString[k] == ',') {
                    u[ui][uj] = std::stof(tmp2);
                    tmp2.clear();
                    uj++;
                } else {
                    tmp2.push_back(uString[k]);
                }
                if (uj == 3) {
                    ui++;
                    uj = 0;
                }
            }
            // based on t and u, calculate chain tm
            BasicFunction::do_rotation(tchain, tmt, qmatchLen, t, u);
            float d0 = 1.24*(cbrt(dbChainLengths[qidx]-15)) -1.8;
            float d02 = d0*d0;
            float tmScore = 0;
            for (unsigned int ci=0; ci<qmatchLen; ci++) {
                float xa_x = assignment.qCaXVec[matchLen + ci];
                float xa_y = assignment.qCaYVec[matchLen + ci];
                float xa_z = assignment.qCaZVec[matchLen + ci];
                float ya_x = tmt.x[ci];
                float ya_y = tmt.y[ci];
                float ya_z = tmt.z[ci];
                float di = BasicFunction::dist(xa_x, xa_y, xa_z, ya_x, ya_y, ya_z);
                float oneDividedDist = 1/(1+di/d02);
                tmScore += oneDividedDist;
            }
            float qTmScore = tmScore / qChainLengths[qidx];
            float dbTmScore = tmScore / dbChainLengths[qidx];
            qTMscores[qidx] = qTmScore;
            dbTMscores[qidx] = dbTmScore;
            matchLen+=qmatchLen;
        }
        if (par_.filtChainTmThr > 0) {
            // check chain-tm-threshold 
            // if cov-mode 0, every chain should be aligned, every tm scores should be higher than the threshold
            int chainpassNum = 0;
            if (par_.covMode == Parameters::COV_MODE_BIDIRECTIONAL) {
                if (dbChainNum != qChainKeys_.size() || dbChainNum != alnChainNum) {
                    return;
                }
                for (size_t qidx = 0; qidx < alnChainNum; qidx++) {
                    if(qTMscores[qidx] < par_.filtChainTmThr) {
                        return;
                    }
                    if(dbTMscores[qidx] < par_.filtChainTmThr) {
                        return;
                    }
                }
            // if cov-mode 1 or 2, min-aligned-chains should have tm higher than the threshold.
            } else if (par_.covMode == Parameters::COV_MODE_TARGET) {
                for (size_t qidx = 0; qidx < alnChainNum; qidx++) {
                    if (dbTMscores[qidx]>= par_.filtChainTmThr) {
                    chainpassNum++; 
                    }
                }
                if(chainpassNum < par_.minAlignedChains) {
                    return;
                }
            } else if (par_.covMode == Parameters::COV_MODE_QUERY) {
                for (size_t qidx = 0; qidx < alnChainNum; qidx++) {
                    if (qTMscores[qidx]>= par_.filtChainTmThr) {
                    chainpassNum++; 
                    }
                }
                if(chainpassNum < par_.minAlignedChains) {
                    return;
                }
            }
        }
        
        // interface-lddt, only check if aligned chains > 1
        // if the interface lddt parameter is set and aligned chain num ==1, then this assignment doesn't pass
        // if the interface lddt parameter isn't set, interfacelddt is printed out as 0 if aligned chain num ==1
        // if aligned chain num > 1, always calculate}
        // with a chain-tm-threshold, only the chains that pass it are compared
        std::vector<unsigned char> inInterface(alnChainNum, 1);
        size_t interfaceChainNum = alnChainNum;
        if (par_.filtChainTmThr > 0 && (par_.covMode == Parameters::COV_MODE_TARGET || par_.covMode == Parameters::COV_MODE_QUERY)) {
            const std::vector<float> &chainTms = (par_.covMode == Parameters::COV_MODE_TARGET) ? dbTMscores : qTMscores;
            interfaceChainNum = 0;
            for (size_t qidx = 0; qidx < alnChainNum; qidx++) {
                inInterface[qidx] = chainTms[qidx] >= par_.filtChainTmThr;
                interfaceChainNum += inInterface[qidx];
            }
        }
        float interfaceLddt = 0;
        if (interfaceChainNum <= 1 && par_.filtInterfaceLddtThr > 0) {
            return;
        } else if (interfaceChainNum > 1) {
            std::vector<int> qcaToResidue(assignment.qResidueLength, -1);
            std::vector<int> dbcaToResidue(assignment.dbResidueLength, -1);
            unsigned int numIncrease = 0;
            unsigned int alnChainSum = 0;
            for (size_t qidx = 0; qidx < alnChainNum; qidx++) {
                std::string backtraceString = Matcher::uncompressAlignment(backtraceVec[qidx]);
                unsigned int qStart = qStartPosVec[qidx];
                unsigned int dbStart = dbStartPosVec[qidx];
                unsigned int qPos = 0;
                unsigned int dbPos = 0;
                for (size_t btPos = 0; btPos < backtraceString.size(); btPos++) {
                    if (backtraceString[btPos] == 'M') {
                        qcaToResidue[alnChainSum + qStart + qPos] = numIncrease;
                        dbcaToResidue[alnChainSum + dbStart + dbPos] = numIncrease++;
                        qPos++;
                        dbPos++;
                    } else if (backtraceString[btPos] == 'I') {
                        qPos++;
                    } else if (backtraceString[btPos] == 'D') {
                        dbPos++;
                    }
                }
                alnChainSum += assignment.matchLenVec[qidx];
            }
            std::vector<float> qIntVecX, qIntVecY, qIntVecZ, dbIntVecX, dbIntVecY, dbIntVecZ;
            alnChainSum = 0;
            unsigned int wholeIntLen = 0;
            for (size_t qidx = 0; qidx < alnChainNum; qidx++) {
                if (!inInterface[qidx]) {
                    alnChainSum += assignment.matchLenVec[qidx];
                    continue;
                }
                std::string backtraceString = Matcher::uncompressAlignment(backtraceVec[qidx]);
                std::vector<int> qchainIsMatch(qChainLengths[qidx], -1);
                std::vector<bool> qchainIsVisited(qChainLengths[qidx], 0);
                unsigned int qStart = qStartPosVec[qidx];
                unsigned int dbStart = dbStartPosVec[qidx];
                unsigned int qPos = 0;
                unsigned int dbPos = 0;
                for (size_t btPos = 0; btPos < backtraceString.size(); btPos++) {
                    if (backtraceString[btPos] == 'M') {
                        qchainIsMatch[qStart + qPos] = dbStart + dbPos;
                        qPos++;
                        dbPos++;
                    } else if (backtraceString[btPos] == 'I') {
                        qPos++;
                    } else if (backtraceString[btPos] == 'D') {
                        dbPos++;
                    }
                }
                std::vector<unsigned int>& qChainInterfaceVec =  qInterfaceVec_[qChainKeyTochainIdx_[qidxToqChainKey[qidx]]];
                wholeIntLen += qChainInterfaceVec.size();
                for (size_t resIdIdx = 0; resIdIdx< qChainInterfaceVec.size(); resIdIdx++) {
                    if(qchainIsMatch[qChainInterfaceVec[resIdIdx]] > -1 && qchainIsVisited[qChainInterfaceVec[resIdIdx]] == 0) {
                        qIntVecX.push_back(assignment.qCaXVec[qcaToResidue[alnChainSum + qChainInterfaceVec[resIdIdx]]]);
                        qIntVecY.push_back(assignment.qCaYVec[qcaToResidue[alnChainSum + qChainInterfaceVec[resIdIdx]]]);
                        qIntVecZ.push_back(assignment.qCaZVec[qcaToResidue[alnChainSum + qChainInterfaceVec[resIdIdx]]]);
                        dbIntVecX.push_back(assignment.dbCaXVec[dbcaToResidue[alnChainSum + qchainIsMatch[qChainInterfaceVec[resIdIdx]]]]);
                        dbIntVecY.push_back(assignment.dbCaYVec[dbcaToResidue[alnChainSum + qchainIsMatch[qChainInterfaceVec[resIdIdx]]]]);
                        dbIntVecZ.push_back(assignment.dbCaZVec[dbcaToResidue[alnChainSum + qchainIsMatch[qChainInterfaceVec[resIdIdx]]]]);
                        qchainIsVisited[qChainInterfaceVec[resIdIdx]] = 1;
                    }
                }
                alnChainSum += assignment.matchLenVec[qidx];
            }
            unsigned int intAlnLen = dbIntVecX.size();
            if (intAlnLen > 0) {
                LDDTCalculator::LDDTScoreResult lddtres = computeUngappedLddtSparse(intAlnLen, &qIntVecX[0], &qIntVecY[0], &qIntVecZ[0], &dbIntVecX[0], &dbIntVecY[0], &dbIntVecZ[0]);
                interfaceLddt = lddtres.avgLddtScore * lddtres.scoreLength / wholeIntLen;
                if (std::isnan(interfaceLddt)) {
                    interfaceLddt = 0;
                }
                if(interfaceLddt < par_.filtInterfaceLddtThr) {
                    return;
                }
            } else if (par_.filtInterfaceLddtThr > 0) {
                return;
            }
        }
        // write down qcov, tcov, qchaintms, tchaintms, interface lddt if everything passed
        std::string result;
        result.append(SSTR(qCov));
        result.append("\t");
        result.append(SSTR(tCov));
        result.append("\t");
        for (unsigned int i = 0; i < qTMscores.size(); i++) {
            result.append(SSTR(qTMscores[i]));
            if(i < qTMscores.size() - 1) {
                result.append(",");
            }
        }
        result.append("\t");
        for (unsigned int i = 0; i < dbTMscores.size(); i++) {
            result.append(SSTR(dbTMscores[i]));
            if(i < dbTMscores.size() - 1) {
                result.append(",");
            }
        }
        result.append("\t");
        result.append(SSTR(interfaceLddt));
        assignment.filterResult = result;
        assignment.filterTComplexId = tComplexId;
        assignment.filterAdjustAlnLen = adjustAlnLen;
        assignment.filterPassed = true;
    }

private:
    const std::vector<unsigned int> &qChainKeys_;
    IndexReader *qDbr_;
    DBReader<unsigned int> *qStructDbr_;
    LocalParameters &par_;

    std::vector<std::vector<unsigned int>> qInterfaceVec_;
    std::map<unsigned int, unsigned int> qChainKeyTochainIdx_;
    unsigned int thread_idx;
};


static void getlookupInfo(
        IndexReader* dbr,
        const std::string &file,
        std::map<unsigned int, unsigned int> &chainKeyToComplexIdLookup,
        std::map<unsigned int, std::vector<unsigned int>> &complexIdToChainKeysLookup,
        std::vector<unsigned int> &complexIdVec,
        std::map<unsigned int, std::string> &chainKeyToChainNameMap
) {
    if (file.length() == 0) {
        return;
    }
    MemoryMapped lookupDB(file, MemoryMapped::WholeFile, MemoryMapped::SequentialScan);
    char *data = (char *) lookupDB.getData();
    char *end = data + lookupDB.mappedSize();
    const char *entry[255];
    unsigned int maxSet = 0;
    while (data < end && *data != '\0') {
        const size_t columns = Util::getWordsOfLine(data, entry, 255);
        if (columns < 3) {
            Debug(Debug::WARNING) << "Not enough columns in lookup file " << file << "\n";
            continue;
        }
        unsigned int complexId = Util::fast_atoi<int>(entry[2]);
        if (complexId > maxSet) {
            maxSet = complexId;
        }
        data = Util::skipLine(data);
    }

    data = (char *) lookupDB.getData();
    end = data + lookupDB.mappedSize();
    std::vector<bool> isVistedSet(maxSet + 1, false);

    while (data < end && *data != '\0') {
        const size_t columns = Util::getWordsOfLine(data, entry, 255);
        if (columns < 3) {
            Debug(Debug::WARNING) << "Not enough columns in lookup file " << file << "\n";
            continue;
        }
        unsigned int chainKey = Util::fast_atoi<int>(entry[0]);
        unsigned int chainDbId = dbr->sequenceReader->getId(chainKey);
        if (chainDbId != NOT_AVAILABLE_CHAIN_KEY) {
            size_t complexId = Util::fast_atoi<int>(entry[2]);
            chainKeyToComplexIdLookup.emplace(chainKey, complexId);
            std::string chainName(entry[1], (entry[2] - entry[1]) - 1);
            size_t lastUnderscoreIndex = chainName.find_last_of('_');
            std::string complexName = chainName.substr(0, lastUnderscoreIndex);
            chainName = chainName.substr(lastUnderscoreIndex + 1, chainName.size()); // 7soy_1.pdb_A -> A
            chainKeyToChainNameMap.emplace(chainKey, chainName);
            if (isVistedSet[complexId] == 0){
                complexIdToChainKeysLookup.emplace(complexId, std::vector<unsigned int>());
                complexIdVec.emplace_back(complexId);
                isVistedSet[complexId] = 1;
            }
            complexIdToChainKeysLookup.at(complexId).emplace_back(chainKey);
        }
        data = Util::skipLine(data);
    }
    lookupDB.close();
}

int scoremultimer(int argc, const char **argv, const Command &command) {
    LocalParameters &par = LocalParameters::getLocalInstance();
    par.parseParameters(argc, argv, command, true, 0, MMseqsParameter::COMMAND_ALIGN);

    DBReader<unsigned int> alnDbr(par.db3.c_str(), par.db3Index.c_str(), par.threads, DBReader<unsigned int>::USE_INDEX|DBReader<unsigned int>::USE_DATA);
    alnDbr.open(DBReader<unsigned int>::LINEAR_ACCCESS);

    int dbType = alnDbr.getDbtype();
    uint16_t extended = DBReader<unsigned int>::getExtendedDbtype(dbType);
    bool needSrc = false;
    if (extended & Parameters::DBTYPE_EXTENDED_INDEX_NEED_SRC) {
        needSrc = true;
        dbType = DBReader<unsigned int>::setExtendedDbtype(dbType, Parameters::DBTYPE_EXTENDED_INDEX_NEED_SRC);
    }
    DBWriter resultWriter(par.db4.c_str(), par.db4Index.c_str(), static_cast<unsigned int>(par.threads), par.compressed, dbType);
    resultWriter.open();

    const bool touch = (par.preloadMode != Parameters::PRELOAD_MODE_MMAP);

    std::string t3DiDbrName =  StructureUtil::getIndexWithSuffix(par.db2, "_ss");
    bool is3DiIdx = Parameters::isEqualDbtype(FileUtil::parseDbType(t3DiDbrName.c_str()), Parameters::DBTYPE_INDEX_DB);
    IndexReader* t3DiDbr = new IndexReader(
        is3DiIdx ? t3DiDbrName : par.db2,
        par.threads,
        needSrc ? IndexReader::SRC_SEQUENCES : IndexReader::SEQUENCES,
        touch ? IndexReader::PRELOAD_INDEX : 0,
        DBReader<unsigned int>::USE_INDEX | DBReader<unsigned int>::USE_DATA,
        needSrc ? "_seq_ss" : "_ss"
    );
    DBReader<unsigned int>* tCaDbr = new DBReader<unsigned int>(
        needSrc? (par.db2 + "_seq_ca").c_str() : (par.db2 + "_ca").c_str(), 
        needSrc? (par.db2 + "_seq_ca.index").c_str() : (par.db2 + "_ca.index").c_str(),
        par.threads,
        DBReader<unsigned int>::USE_INDEX|DBReader<unsigned int>::USE_DATA
    );
    tCaDbr->open(DBReader<unsigned int>::NOSORT);

    IndexReader* q3DiDbr = NULL;
    DBReader<unsigned int> *qCaDbr = NULL;
    bool sameDB = false;
    if (par.db1 == par.db2) {
        sameDB = true;
        q3DiDbr = t3DiDbr;
        qCaDbr = tCaDbr;
    } else {
        q3DiDbr = new IndexReader(
                StructureUtil::getIndexWithSuffix(par.db1, "_ss"),
                par.threads, IndexReader::SEQUENCES,
                touch ? IndexReader::PRELOAD_INDEX : 0,
                DBReader<unsigned int>::USE_INDEX | DBReader<unsigned int>::USE_DATA
        );
        qCaDbr = new DBReader<unsigned int>((par.db1 + "_ca").c_str(), (par.db1 + "_ca.index").c_str(),
        par.threads, DBReader<unsigned int>::USE_INDEX|DBReader<unsigned int>::USE_DATA);
        qCaDbr->open(DBReader<unsigned int>::NOSORT);
    }

    const float minAssignedChainsRatio = par.minAssignedChainsThreshold > MAX_ASSIGNED_CHAIN_RATIO ? MAX_ASSIGNED_CHAIN_RATIO : par.minAssignedChainsThreshold;
    int monomerIncludeMode = par.monomerIncludeMode;
    std::vector<unsigned int> qComplexIndices;
    std::vector<unsigned int> dbComplexIndices;
    chainKeyToComplexId_t qChainKeyToComplexIdMap, dbChainKeyToComplexIdMap;
    complexIdToChainKeys_t dbComplexIdToChainKeysMap, qComplexIdToChainKeysMap;
    chainKeyToChainName_t qChainKeyToChainNameMap, dbChainKeyToChainNameMap;
    std::string qLookupFile = par.db1 + ".lookup";
    std::string dbLookupFile = needSrc ? par.db2 + "_seq.lookup" : par.db2 + ".lookup";
    getlookupInfo(q3DiDbr, qLookupFile, qChainKeyToComplexIdMap, qComplexIdToChainKeysMap, qComplexIndices, qChainKeyToChainNameMap);
    if (sameDB) {
        dbChainKeyToComplexIdMap = qChainKeyToComplexIdMap;
        dbComplexIdToChainKeysMap = qComplexIdToChainKeysMap;
        dbComplexIndices = qComplexIndices;
        dbChainKeyToChainNameMap = qChainKeyToChainNameMap;
    } else {
        getlookupInfo(t3DiDbr, dbLookupFile, dbChainKeyToComplexIdMap, dbComplexIdToChainKeysMap, dbComplexIndices, dbChainKeyToChainNameMap);
    }
    // seems not used
    // qChainKeyToChainNameMap.clear();
    // dbChainKeyToChainNameMap.clear();
    // a slot is the position of a target complex in the lookup order
    unsigned int maxDbChainKey = 0;
    for (chainKeyToComplexId_t::const_iterator it = dbChainKeyToComplexIdMap.begin(); it != dbChainKeyToComplexIdMap.end(); ++it) {
        maxDbChainKey = std::max(maxDbChainKey, it->first);
    }
    std::map<unsigned int, unsigned int> dbComplexIdToSlot;
    for (size_t slot = 0; slot < dbComplexIndices.size(); slot++) {
        dbComplexIdToSlot.emplace(dbComplexIndices[slot], (unsigned int) slot);
    }
    std::vector<unsigned int> dbChainKeyToComplexSlotVec(static_cast<size_t>(maxDbChainKey) + 1, NOT_AVAILABLE_CHAIN_KEY);
    for (chainKeyToComplexId_t::const_iterator it = dbChainKeyToComplexIdMap.begin(); it != dbChainKeyToComplexIdMap.end(); ++it) {
        std::map<unsigned int, unsigned int>::const_iterator slotIt = dbComplexIdToSlot.find(it->second);
        if (slotIt != dbComplexIdToSlot.end()) {
            dbChainKeyToComplexSlotVec[it->first] = slotIt->second;
        }
    }
    // Filter when multimercluster OR filtering paramters are set by user.
    const bool useFilter = (par.filtMultTmThr + par.filtChainTmThr + par.filtInterfaceLddtThr > 0);
    spareThreads = 0;
    Debug::Progress progress(qComplexIndices.size());
#ifdef OPENMP
    omp_set_max_active_levels(2);
#endif

#pragma omp parallel
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        QueryChainResults queryChainResults;
        QueryComplexLines queryLines(alnDbr, dbChainKeyToComplexSlotVec, dbComplexIndices.size(), thread_idx);
        SearchResult searchResult;
        std::vector<Assignment> assignments;
        std::map<unsigned int, const Assignment *> tCompBestAssignment;
        ComplexScorer complexScorer(q3DiDbr, t3DiDbr, qCaDbr, tCaDbr, thread_idx, minAssignedChainsRatio, monomerIncludeMode, par.threads);
#pragma omp for schedule(dynamic, 1) nowait
        // for each q complex
        for (size_t qCompIdx = 0; qCompIdx < qComplexIndices.size(); qCompIdx++) {
            std::vector<unsigned int> &qChainKeys = qComplexIdToChainKeysMap.at(qComplexIndices[qCompIdx]);
            if (monomerIncludeMode == SKIP_MONOMERS && qChainKeys.size() < MULTIPLE_CHAINED_COMPLEX) {
                for (size_t qChainKeyIdx = 0; qChainKeyIdx < qChainKeys.size(); qChainKeyIdx++) {
                    resultWriter.writeData("", 0, qChainKeys[qChainKeyIdx], thread_idx);
                }
                progress.updateProgress();
                continue;
            }
            queryLines.read(qChainKeys);
            if (queryLines.empty()) {
                for (size_t qChainKeyIdx = 0; qChainKeyIdx < qChainKeys.size(); qChainKeyIdx++) {
                    resultWriter.writeData("", 0, qChainKeys[qChainKeyIdx], thread_idx);
                }
                continue;
            }
            ComplexFilter filter(qChainKeys, q3DiDbr, qCaDbr, par, thread_idx);
            if (useFilter) {
                filter.computeInterfaceRegion();
            }
            // for each db complex with alignments
            for (size_t dbIdx = 0; dbIdx < queryLines.size(); dbIdx++) {
                const unsigned int dbComplexId = dbComplexIndices[queryLines.getDbComplexSlot(dbIdx)];
                complexScorer.getSearchResult(qChainKeys, dbComplexIdToChainKeysMap.at(dbComplexId), queryLines.begin(dbIdx), queryLines.end(dbIdx), searchResult);
                if (searchResult.alnVec.empty()) {
                    searchResult.clear();
                    continue;
                }
                const size_t firstNew = assignments.size();
                complexScorer.getAssignments(searchResult, assignments, useFilter);
                if (useFilter) {
                    for (size_t i = firstNew; i < assignments.size(); i++) {
                        filter.filterAssignment(assignments[i], dbChainKeyToComplexIdMap, dbComplexIdToChainKeysMap);
                        assignments[i].releaseCoordinates();
                    }
                }
                searchResult.clear();
            }
            SORT_SERIAL(assignments.begin(), assignments.end(), compareAssignment);
            for (unsigned int assignmentId = 0; assignmentId < assignments.size(); assignmentId++) {
                assignments[assignmentId].assignmentId = assignmentId;
            }
            queryChainResults.reset(qChainKeys);
            if (useFilter) {
                // the best assignment per target complex
                for (const Assignment &assignment : assignments) {
                    if (!assignment.filterPassed) {
                        continue;
                    }
                    const Assignment *&best = tCompBestAssignment[assignment.filterTComplexId];
                    if (best == NULL || assignment.filterAdjustAlnLen > best->filterAdjustAlnLen) {
                        best = &assignment;
                    }
                }
                for (const auto &pair : tCompBestAssignment) {
                    queryChainResults.add(*pair.second);
                }
            } else {
                for (Assignment &assignment : assignments) {
                    // --min-aligned-chains is applied even without the filtering parameters
                    if (assignment.chainToChainResults.size() >= (size_t) par.minAlignedChains) {
                        queryChainResults.add(assignment);
                    }
                    std::vector<resultToWriteWithKey_t>().swap(assignment.chainToChainResults);
                }
            }
            queryChainResults.write(qChainKeys, resultWriter, thread_idx);

            queryLines.clear();
            assignments.clear();
            tCompBestAssignment.clear();
            progress.updateProgress();
        }
        releaseSpareThreads(1);
    }
    alnDbr.close();
    delete t3DiDbr;
    tCaDbr->close();
    delete tCaDbr;
    if (!sameDB) {
        delete q3DiDbr;
        qCaDbr->close();
        delete qCaDbr;
    }
    resultWriter.close(false);
    return EXIT_SUCCESS;
}
