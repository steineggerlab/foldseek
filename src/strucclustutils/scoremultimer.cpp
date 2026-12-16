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
#include <atomic>
#include <cstdint>

#ifdef OPENMP
#include <omp.h>
#endif
#define INTERFACE_THRESHOLD 8

static inline float tmD0(int len) {
    if (len <= 21) {
        return 0.5f;
    }
    return std::max(0.5f, 1.24f * std::cbrt(len - 15.0f) - 1.8f);
}

// carrying chainToChainAlignments from the same query and target complex
struct SearchResult {
    SearchResult() {}
    SearchResult(std::vector<unsigned int> &qChainKeys, unsigned int qResidueLen, std::vector<unsigned int> &dbChainKeys, unsigned int dbResidueLen, const std::vector<ChainToChainAln> &alnVec) : qChainKeys(qChainKeys), dbChainKeys(dbChainKeys), qResidueLen(qResidueLen), dbResidueLen(dbResidueLen), alnVec(alnVec) {}

    std::vector<unsigned int> qChainKeys;
    std::vector<unsigned int> dbChainKeys;
    unsigned int qResidueLen;
    unsigned int dbResidueLen;
    std::vector<ChainToChainAln> alnVec;

    void resetDbComplex(std::vector<unsigned int> &chainKeys, unsigned int residueLen) {
        dbChainKeys = chainKeys;
        dbResidueLen = residueLen;
    }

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
        alnVec.clear();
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

static LDDTCalculator::LDDTScoreResult computeUngappedLddtSparse(unsigned int len, const float *qx, const float *qy, const float *qz,
                                                                  const float *tx, const float *ty, const float *tz) {
    const float CUTOFF = LDDTCalculator::CUTOFF;
    const float CUTOFF_SQUARED = LDDTCalculator::CUTOFF_SQUARED;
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

    std::vector<float> norm(len, 0.0f);
    for (size_t b = 0; b < grid.box_index.size(); b++) {
        std::tuple<int, int, int> c = grid.box_index[b].first;
        std::pair<size_t, size_t> members = grid.box_index[b].second;
        for (int ox = -2; ox <= 2; ox++) {
            for (int oy = -2; oy <= 2; oy++) {
                for (int oz = -2; oz <= 2; oz++) {
                    std::tuple<int, int, int> key = std::make_tuple(std::get<0>(c) + ox, std::get<1>(c) + oy, std::get<2>(c) + oz);
                    std::pair<size_t, size_t> other = grid.getBoxMemberRange(key);
                    for (size_t i = members.first; i < members.second; i++) {
                        int col = grid.box[i].second;
                        for (size_t j = other.first; j < other.second; j++) {
                            int row = grid.box[j].second;
                            if (row != col && lddtDist2(queryCoordinates[row], queryCoordinates[col]) < CUTOFF_SQUARED) {
                                norm[col] += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    for (unsigned int col = 0; col < len; col++) {
        norm[col] = (norm[col] != 0) ? 1 / norm[col] : LDDTCalculator::INF;
    }

    const int DIR = 14;
    int dx[DIR] = {0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0};
    int dy[DIR] = {0, 1, 1, 1, 0, 0, 0, -1, -1, -1, 1, 1, 1, 0};
    int dz[DIR] = {0, 1, 0, -1, 1, 0, -1, 1, 0, -1, 1, 0, -1, 1};
    std::vector<float> reduceScore(std::max(1u, len), 0.0f);
    std::vector<char> visited(grid.box_index.size(), 0);
    for (unsigned int alignIdx = 0; alignIdx < len; alignIdx++) {
        std::tuple<int, int, int> boxCoord = grid.getGridCoordinates(queryCoordinates[alignIdx]);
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
                size_t i2 = (dir == 0) ? i + 1 : primeMembers.first;
                for (; i2 < primeMembers.second; i2++) {
                    int q2 = grid.box[i2].second;
                    if (q1 != q2 && lddtDist2(queryCoordinates[q1], queryCoordinates[q2]) < CUTOFF_SQUARED) {
                        float distance = sqrt(lddtDist2(queryCoordinates[q1], queryCoordinates[q2]));
                        float distSub = sqrt(lddtDist2(tRows[q1], tRows[q2]));
                        float d_l = std::abs(distance - distSub);
                        float score = 0.25 * ((d_l < 0.5) + (d_l < 1.0) + (d_l < 2.0) + (d_l < 4.0));
                        reduceScore[q2] += score;
                        reduceScore[q1] += score;
                    }
                }
            }
        }
    }
    for (unsigned int idx = 0; idx < len; idx++) {
        reduceScore[idx] *= norm[idx];
    }
    (void) CUTOFF;
    return LDDTCalculator::LDDTScoreResult(reduceScore.data(), len);
}
// compute complex tm score
// carrying final output lines
struct Assignment {
    Assignment() {}
    Assignment(unsigned int qLength, unsigned int dbLength): qResidueLength(qLength), dbResidueLength(dbLength), matches(0) {}
    bool filterPassed = false;
    unsigned int filterTComplexId = 0;
    float filterAdjustAlnLen = 0;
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

    void appendChainToChainAln(ChainToChainAln &aln) {
        matches += aln.matches;
        qCaXVec.insert(qCaXVec.end(), aln.qChain.caVecX.begin(), aln.qChain.caVecX.end());
        qCaYVec.insert(qCaYVec.end(), aln.qChain.caVecY.begin(), aln.qChain.caVecY.end());
        qCaZVec.insert(qCaZVec.end(), aln.qChain.caVecZ.begin(), aln.qChain.caVecZ.end());
        dbCaXVec.insert(dbCaXVec.end(), aln.dbChain.caVecX.begin(), aln.dbChain.caVecX.end());
        dbCaYVec.insert(dbCaYVec.end(), aln.dbChain.caVecY.begin(), aln.dbChain.caVecY.end());
        dbCaZVec.insert(dbCaZVec.end(), aln.dbChain.caVecZ.begin(), aln.dbChain.caVecZ.end());
        matchLenVec.push_back(aln.matches);
        chainToChainResults.emplace_back(aln.qChain.chainKey, aln.resultToWrite);
    }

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

    void reset() {
        matches = 0;
        qCaXVec.clear();
        qCaYVec.clear();
        qCaZVec.clear();
        dbCaXVec.clear();
        dbCaYVec.clear();
        dbCaZVec.clear();
        uString.clear();
        tString.clear();
        chainToChainResults.clear();
        assignmentResult.clear();
        filterResult.clear();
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

    void getChainToChainResult(const unsigned int qChainKey, std::string &chainToChainResult) const {
        for (auto & chainResultWithKey: chainToChainResults) {
            if (chainResultWithKey.first != qChainKey) {
                continue;
            }
            chainToChainResult = chainResultWithKey.second;
            return;
        }
    }
};

struct NeighborsWithDist {
    NeighborsWithDist(unsigned int neighbor, float dist) : neighbor(neighbor), dist(dist) {}
    unsigned int neighbor;
    float dist;
};

bool compareChainToChainAlnByDbComplexId(const ChainToChainAln &first, const ChainToChainAln &second) {
    if (first.dbChain.complexId < second.dbChain.complexId) {
        return true;
    }
    if (first.dbChain.complexId > second.dbChain.complexId) {
        return false;
    }

    if (first.qChain.chainKey < second.qChain.chainKey) {
        return true;
    }
    if (first.qChain.chainKey > second.qChain.chainKey) {
        return false;
    }

    if (first.dbChain.chainKey < second.dbChain.chainKey) {
        return true;
    }
    if (first.dbChain.chainKey > second.dbChain.chainKey) {
        return false;
    }
    return false;
}

bool compareChainToChainAln(const ChainToChainAln &first, const ChainToChainAln &second) {
    if (first.qChain.chainKey < second.qChain.chainKey) {
        return true;
    }
    if (first.qChain.chainKey > second.qChain.chainKey) {
        return false;
    }

    if (first.dbChain.chainKey < second.dbChain.chainKey) {
        return true;
    }
    if (first.dbChain.chainKey > second.dbChain.chainKey) {
        return false;
    }
    return false;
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

void getResult(std::string &result, std::string &currentResult, const Assignment &assignment) {
    // currentResult.append("\t" + assignment.assignmentResult + "\t" + std::to_string(assignment.assignmentId));
    // if (!assignment.filterResult.empty()) {
    //     currentResult.append("\t" + assignment.filterResult);
    // }
    currentResult.append("\t" + assignment.assignmentResult);
    if (!assignment.filterResult.empty()) {
        currentResult.append("\t" + assignment.filterResult);
    }
    currentResult.append(  + "\t" + std::to_string(assignment.assignmentId));
    currentResult.append("\n");
    result.append(currentResult);
}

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
            if (!qFoundChainKeys.insert(searchResult.alnVec[neighborIdx].qChain.chainKey).second)
                return true;

            if (!dbFoundChainKeys.insert(searchResult.alnVec[neighborIdx].dbChain.chainKey).second)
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
            unsigned int qKey = aln.qChain.chainKey;
            unsigned int dbKey = aln.dbChain.chainKey;
            float tmScore = aln.tmScore;
            qBestTmScore[qKey] = std::max(tmScore, qBestTmScore[qKey]);
            dbBestTmScore[dbKey] = std::max(tmScore, dbBestTmScore[dbKey]);
        }
        size_t alnIdx = 0;
        while (alnIdx < searchResult.alnVec.size()) {
            unsigned int qKey = searchResult.alnVec[alnIdx].qChain.chainKey;
            unsigned int dbKey = searchResult.alnVec[alnIdx].dbChain.chainKey;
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
            if (!qFoundChainKeys.insert(searchResult.alnVec[neighborWithDist.neighbor].qChain.chainKey).second)
                break;
            if (!dbFoundChainKeys.insert(searchResult.alnVec[neighborWithDist.neighbor].dbChain.chainKey).second)
                break;
            neighbors.emplace_back(neighborWithDist.neighbor);
        }
    }
};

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
class ComplexScorer {
public:
    ComplexScorer(IndexReader *q3diDbr, IndexReader *t3diDbr, DBReader<unsigned int> &alnDbr, DBReader<unsigned int> *qCaDbr, DBReader<unsigned int> *tCaDbr, unsigned int thread_idx, float minAssignedChainsRatio, int monomerIncludeMode, int nestedThreads)
        : q3diDbr(q3diDbr), t3diDbr(t3diDbr), alnDbr(alnDbr), qCaDbr(qCaDbr), tCaDbr(tCaDbr), thread_idx(thread_idx), minAssignedChainsRatio(minAssignedChainsRatio), monomerIncludeMode(monomerIncludeMode), nestedThreads(std::max(1, nestedThreads))  {
        maxChainLen = std::max(q3diDbr->sequenceReader->getMaxSeqLen()+1, t3diDbr->sequenceReader->getMaxSeqLen()+1);
        maxResLen = maxChainLen * 2;
        tmAligner = new TMaligner(maxResLen, false, true, false);
    }
    ~ComplexScorer() {
        delete tmAligner;
        for (size_t i = 0; i < workerAligners.size(); i++) {
            delete workerAligners[i];
        }
        for (size_t i = 0; i < assignmentAligners.size(); i++) {
            delete assignmentAligners[i];
        }
    }

    void getSearchResultLinesMap(std::vector<unsigned int> &qChainKeys, alignmentLinesMap_t &alignmentLinesMap, const std::vector<unsigned int> &dbChainKeyToComplexSlotVec, const std::vector<unsigned int> &dbComplexSlotToId, std::vector<unsigned int> &dbComplexIds, std::vector<unsigned int> &dbComplexSeenEpoch, unsigned int epoch) {
        qResLen = getQueryResidueLength(qChainKeys);
        if (qResLen == 0) {
            return;
        }

        for (auto qChainKey: qChainKeys) {
            unsigned int qDbKey = alnDbr.getId(qChainKey);
            if (qDbKey == NOT_AVAILABLE_CHAIN_KEY) {
                continue;
            }
            char *data = alnDbr.getData(qDbKey, thread_idx);
            size_t dataSize = alnDbr.getDataSize();
            if (*data == '\0') {
                continue;
            }
            char dbKeyBuffer[256];
            char lineBuffer[1024];
            while (*data != '\0') {
                Util::parseKey(data, dbKeyBuffer);
                const auto dbChainKey = static_cast<unsigned int>(strtoul(dbKeyBuffer, NULL, 10));
                const unsigned int dbComplexSlot = dbChainKey < dbChainKeyToComplexSlotVec.size()
                                                   ? dbChainKeyToComplexSlotVec[dbChainKey]
                                                   : NOT_AVAILABLE_CHAIN_KEY;
                if (dbComplexSlot != NOT_AVAILABLE_CHAIN_KEY) {
                    if (dbComplexSeenEpoch[dbComplexSlot] != epoch) {
                        dbComplexSeenEpoch[dbComplexSlot] = epoch;
                        dbComplexIds.emplace_back(dbComplexSlot);
                    }
                    Util::getLine(data, dataSize, lineBuffer, 1024);
                    alignmentLinesMap.insert({{qChainKey, dbChainKey}, static_cast<std::string>(lineBuffer)});
                }
                data = Util::skipLine(data);
            } // while end
        } // for end
        SORT_SERIAL(dbComplexIds.begin(), dbComplexIds.end());
        for (size_t i = 0; i < dbComplexIds.size(); i++) {
            dbComplexIds[i] = dbComplexSlotToId[dbComplexIds[i]];
        }
    }

    void getSearchResultByDbComplex(unsigned int qComplexId, unsigned int dbComplexId, std::vector<unsigned int> &qChainKeys, std::vector<unsigned int> &dbChainKeys, alignmentLinesMap_t &alignmentLinesMap, SearchResult &searchResult) {
        bool hasBacktrace = false;
        unsigned int dbResLen = getDbResidueLength(dbChainKeys);
        if (dbResLen == 0) {
            removeCurrAlnLines(qChainKeys, dbChainKeys, alignmentLinesMap);
            return;
        }
        const int extra = claimSpareThreads((int) std::min((size_t) nestedThreads, qChainKeys.size() * dbChainKeys.size()) - 1);
        if (extra > 0) {
            getSearchResultByDbComplexParallel(qComplexId, dbComplexId, qChainKeys, dbChainKeys, dbResLen, alignmentLinesMap, searchResult, extra);
            releaseSpareThreads(extra);
            return;
        }

        Coordinate16 qCoords;
        Coordinate16 tCoords;
        currAlns.clear();
        Chain qChain;
        Chain dbChain;
        // for each chain from the query Complex
        for (auto qChainKey: qChainKeys) {
            Matcher::result_t qAlnResult;
            if (!getQueryAlnResult(qChainKey, dbChainKeys, alignmentLinesMap, qAlnResult)) {
                return;
            }
            size_t qDbId = qCaDbr->getId(qChainKey);
            char *qCaData = qCaDbr->getData(qDbId, thread_idx);
            size_t qCaLength = qCaDbr->getEntryLen(qDbId);
            unsigned int qLen = qAlnResult.qLen;
            float *queryCaData = qCoords.read(qCaData, qAlnResult.qLen, qCaLength);
            qChain = Chain(qComplexId, qChainKey);
            tmAligner->initQuery(queryCaData, &queryCaData[qLen], &queryCaData[qLen * 2], NULL, qLen);
            // for each alignment from the query chain
            for (auto dbChainKey: dbChainKeys) {
                alignmentLinesMap_t::iterator alnLineIt = alignmentLinesMap.find({qChainKey, dbChainKey});
                if (alnLineIt == alignmentLinesMap.end()) {
                    continue;
                }
                if (alnLineIt->second.empty()) {
                    alignmentLinesMap.erase(alnLineIt);
                    continue;
                }
                Matcher::result_t dbAlnResult = Matcher::parseAlignmentRecord(alnLineIt->second.c_str());
                if (dbAlnResult.backtrace.empty()) {
                    alignmentLinesMap.erase(alnLineIt);
                    continue;
                }
                hasBacktrace = true;
                size_t tCaId = tCaDbr->getId(dbChainKey);
                char *tCaData = tCaDbr->getData(tCaId, thread_idx);
                size_t tCaLength = tCaDbr->getEntryLen(tCaId);
                unsigned int dbLen = dbAlnResult.dbLen;
                float *targetCaData = tCoords.read(tCaData, dbLen, tCaLength);
                dbChain = Chain(dbComplexId, dbChainKey);
                TMaligner::TMscoreResult tmResult = tmAligner->computeTMscore(targetCaData, &targetCaData[dbLen], &targetCaData[dbLen * 2], dbLen, dbAlnResult.qStartPos, dbAlnResult.dbStartPos, Matcher::uncompressAlignment(dbAlnResult.backtrace), dbAlnResult.qLen);
                currAlns.emplace_back(qChain, dbChain, queryCaData, targetCaData, dbAlnResult, tmResult);
                alignmentLinesMap.erase(alnLineIt);
            }
        } // for end

        // When no alignment is found.
        if (currAlns.empty()) {
            return;
        }

        // When alignments have no backtrace
        if (!hasBacktrace) {
            Debug(Debug::ERROR) << "Backtraces are required. Please run search with '-a' option.\n";
            EXIT(EXIT_FAILURE);
        }

        SORT_SERIAL(currAlns.begin(), currAlns.end(), compareChainToChainAln);
        searchResult.qChainKeys = qChainKeys;
        searchResult.dbChainKeys = dbChainKeys;
        searchResult.qResidueLen = qResLen;
        searchResult.dbResidueLen = dbResLen;
        searchResult.alnVec.swap(currAlns);
        currAlns.clear();
        searchResult.standardize(monomerIncludeMode);
    }

    void getSearchResultByDbComplexParallel(unsigned int qComplexId, unsigned int dbComplexId, std::vector<unsigned int> &qChainKeys, std::vector<unsigned int> &dbChainKeys, unsigned int dbResLen, alignmentLinesMap_t &alignmentLinesMap, SearchResult &searchResult, int extra) {
        currAlns.clear();
        std::vector<unsigned int> qLens(qChainKeys.size());
        for (size_t qIdx = 0; qIdx < qChainKeys.size(); qIdx++) {
            Matcher::result_t qAlnResult;
            if (!getQueryAlnResult(qChainKeys[qIdx], dbChainKeys, alignmentLinesMap, qAlnResult)) {
                return;
            }
            qLens[qIdx] = qAlnResult.qLen;
        }

        Coordinate16 coords;
        std::vector<std::vector<float> > qCaCache(qChainKeys.size());
        for (size_t qIdx = 0; qIdx < qChainKeys.size(); qIdx++) {
            size_t qDbId = qCaDbr->getId(qChainKeys[qIdx]);
            char *qCaData = qCaDbr->getData(qDbId, thread_idx);
            size_t qCaLength = qCaDbr->getEntryLen(qDbId);
            float *queryCaData = coords.read(qCaData, qLens[qIdx], qCaLength);
            qCaCache[qIdx].assign(queryCaData, queryCaData + qLens[qIdx] * 3);
        }
        std::vector<std::vector<float> > dbCaCache(dbChainKeys.size());
        std::vector<unsigned int> dbCaLen(dbChainKeys.size(), 0);
        for (size_t dbIdx = 0; dbIdx < dbChainKeys.size(); dbIdx++) {
            size_t seqId = t3diDbr->sequenceReader->getId(dbChainKeys[dbIdx]);
            size_t tCaId = tCaDbr->getId(dbChainKeys[dbIdx]);
            if (seqId == NOT_AVAILABLE_CHAIN_KEY || tCaId == NOT_AVAILABLE_CHAIN_KEY) {
                continue;
            }
            unsigned int dbLen = t3diDbr->sequenceReader->getSeqLen(seqId);
            char *tCaData = tCaDbr->getData(tCaId, thread_idx);
            size_t tCaLength = tCaDbr->getEntryLen(tCaId);
            float *targetCaData = coords.read(tCaData, dbLen, tCaLength);
            dbCaCache[dbIdx].assign(targetCaData, targetCaData + dbLen * 3);
            dbCaLen[dbIdx] = dbLen;
        }

        std::vector<unsigned int> taskQIdx;
        std::vector<unsigned int> taskDbIdx;
        std::vector<const std::string *> taskLine;
        for (size_t qIdx = 0; qIdx < qChainKeys.size(); qIdx++) {
            for (size_t dbIdx = 0; dbIdx < dbChainKeys.size(); dbIdx++) {
                alignmentLinesMap_t::iterator alnLineIt = alignmentLinesMap.find({qChainKeys[qIdx], dbChainKeys[dbIdx]});
                if (alnLineIt == alignmentLinesMap.end()) {
                    continue;
                }
                if (alnLineIt->second.empty()) {
                    alignmentLinesMap.erase(alnLineIt);
                    continue;
                }
                taskQIdx.emplace_back(qIdx);
                taskDbIdx.emplace_back(dbIdx);
                taskLine.emplace_back(&alnLineIt->second);
            }
        }
        const size_t taskCount = taskLine.size();
        std::vector<ChainToChainAln> results(taskCount);
        std::vector<char> status(taskCount, 0);

        if (workerAligners.size() < (size_t) (1 + extra)) {
            for (int i = workerAligners.size(); i < 1 + extra; i++) {
                workerAligners.emplace_back(new TMaligner(maxChainLen * 2, false, true, false));
            }
        }
        int anyBacktrace = 0;
#pragma omp parallel num_threads(1 + extra) reduction(|:anyBacktrace)
        {
            int workerIdx = 0;
#ifdef OPENMP
            workerIdx = omp_get_thread_num();
#endif
            TMaligner *aligner = workerAligners[workerIdx];
            size_t currQIdx = SIZE_MAX;
#pragma omp for schedule(dynamic, 16)
            for (size_t taskIdx = 0; taskIdx < taskCount; taskIdx++) {
                Matcher::result_t dbAlnResult = Matcher::parseAlignmentRecord(taskLine[taskIdx]->c_str());
                if (dbAlnResult.backtrace.empty()) {
                    continue;
                }
                anyBacktrace = 1;
                const unsigned int qIdx = taskQIdx[taskIdx];
                const unsigned int dbIdx = taskDbIdx[taskIdx];
                const unsigned int dbLen = dbAlnResult.dbLen;
                if (dbCaCache[dbIdx].empty() || dbCaLen[dbIdx] != dbLen) {
                    status[taskIdx] = 2;
                    continue;
                }
                const unsigned int qLen = qLens[qIdx];
                float *queryCaData = qCaCache[qIdx].data();
                float *targetCaData = dbCaCache[dbIdx].data();
                if (currQIdx != qIdx) {
                    aligner->initQuery(queryCaData, &queryCaData[qLen], &queryCaData[qLen * 2], NULL, qLen);
                    currQIdx = qIdx;
                }
                TMaligner::TMscoreResult tmResult = aligner->computeTMscore(targetCaData, &targetCaData[dbLen], &targetCaData[dbLen * 2], dbLen, dbAlnResult.qStartPos, dbAlnResult.dbStartPos, Matcher::uncompressAlignment(dbAlnResult.backtrace), dbAlnResult.qLen);
                Chain qChain(qComplexId, qChainKeys[qIdx]);
                Chain dbChain(dbComplexId, dbChainKeys[dbIdx]);
                results[taskIdx] = ChainToChainAln(qChain, dbChain, queryCaData, targetCaData, dbAlnResult, tmResult);
                status[taskIdx] = 1;
            }
        }

        Coordinate16 tCoords;
        size_t serialQIdx = SIZE_MAX;
        for (size_t taskIdx = 0; taskIdx < taskCount; taskIdx++) {
            if (status[taskIdx] == 1) {
                currAlns.emplace_back(std::move(results[taskIdx]));
            } else if (status[taskIdx] == 2) {
                Matcher::result_t dbAlnResult = Matcher::parseAlignmentRecord(taskLine[taskIdx]->c_str());
                const unsigned int qIdx = taskQIdx[taskIdx];
                const unsigned int dbChainKey = dbChainKeys[taskDbIdx[taskIdx]];
                const unsigned int qLen = qLens[qIdx];
                float *queryCaData = qCaCache[qIdx].data();
                if (serialQIdx != qIdx) {
                    tmAligner->initQuery(queryCaData, &queryCaData[qLen], &queryCaData[qLen * 2], NULL, qLen);
                    serialQIdx = qIdx;
                }
                size_t tCaId = tCaDbr->getId(dbChainKey);
                char *tCaData = tCaDbr->getData(tCaId, thread_idx);
                size_t tCaLength = tCaDbr->getEntryLen(tCaId);
                unsigned int dbLen = dbAlnResult.dbLen;
                float *targetCaData = tCoords.read(tCaData, dbLen, tCaLength);
                TMaligner::TMscoreResult tmResult = tmAligner->computeTMscore(targetCaData, &targetCaData[dbLen], &targetCaData[dbLen * 2], dbLen, dbAlnResult.qStartPos, dbAlnResult.dbStartPos, Matcher::uncompressAlignment(dbAlnResult.backtrace), dbAlnResult.qLen);
                Chain qChain(qComplexId, qChainKeys[qIdx]);
                Chain dbChain(dbComplexId, dbChainKey);
                currAlns.emplace_back(qChain, dbChain, queryCaData, targetCaData, dbAlnResult, tmResult);
            }
        }
        std::vector<ChainToChainAln>().swap(results);
        for (size_t taskIdx = 0; taskIdx < taskCount; taskIdx++) {
            alignmentLinesMap.erase({qChainKeys[taskQIdx[taskIdx]], dbChainKeys[taskDbIdx[taskIdx]]});
        }

        if (currAlns.empty()) {
            return;
        }
        if (!anyBacktrace) {
            Debug(Debug::ERROR) << "Backtraces are required. Please run search with '-a' option.\n";
            EXIT(EXIT_FAILURE);
        }
        SORT_SERIAL(currAlns.begin(), currAlns.end(), compareChainToChainAln);
        searchResult.qChainKeys = qChainKeys;
        searchResult.dbChainKeys = dbChainKeys;
        searchResult.qResidueLen = qResLen;
        searchResult.dbResidueLen = dbResLen;
        searchResult.alnVec.swap(currAlns);
        currAlns.clear();
        searchResult.standardize(monomerIncludeMode);
    }
    void getAssignments(SearchResult &searchResult, std::vector<Assignment> &assignments, bool keepCoordinates) {
        if (maxResLen < maxChainLen * std::min(searchResult.qChainKeys.size(),  searchResult.dbChainKeys.size())) {
            delete tmAligner;
            maxResLen = std::max(searchResult.qChainKeys.size(), searchResult.dbChainKeys.size()) * maxChainLen;
            tmAligner = new TMaligner(maxResLen, false, true, false);
        }
        finalClusters.clear();
        DBSCANCluster dbscanCluster(searchResult, finalClusters, minAssignedChainsRatio);
        if (!dbscanCluster.getAlnClusters()) {
            finalClusters.clear();
            return;
        }
        const int extra = claimSpareThreads((int) std::min((size_t) nestedThreads, finalClusters.size()) - 1);
        if (extra > 0) {
            getAssignmentsParallel(searchResult, assignments, keepCoordinates, extra);
            releaseSpareThreads(extra);
            finalClusters.clear();
            return;
        }
        for (auto &cluster : finalClusters) {
            Assignment assignment(searchResult.qResidueLen, searchResult.dbResidueLen);
            for (auto alnIdx : cluster) {
                assignment.appendChainToChainAln(searchResult.alnVec[alnIdx]);
            }
            // matches==0 ? skip
            if (!assignment.getTmScore(*tmAligner)) {
                continue;
            }
            assignment.updateResultToWriteLines();
            if (!keepCoordinates) {
                assignment.releaseCoordinates();
            }
            assignments.emplace_back(std::move(assignment));
        }
        finalClusters.clear();
    }

    void getAssignmentsParallel(SearchResult &searchResult, std::vector<Assignment> &assignments, bool keepCoordinates, int extra) {
        std::vector<const cluster_t *> clusters;
        clusters.reserve(finalClusters.size());
        for (const cluster_t &cluster : finalClusters) {
            clusters.push_back(&cluster);
        }
        if (assignmentAlignerLen < maxResLen) {
            for (size_t i = 0; i < assignmentAligners.size(); i++) {
                delete assignmentAligners[i];
            }
            assignmentAligners.clear();
            assignmentAlignerLen = maxResLen;
        }
        while (assignmentAligners.size() < (size_t) extra) {
            assignmentAligners.push_back(new TMaligner(assignmentAlignerLen, false, true, false));
        }
        std::vector<Assignment> results(clusters.size());
        std::vector<char> ok(clusters.size(), 0);
#pragma omp parallel num_threads(1 + extra)
        {
            int workerIdx = 0;
#ifdef OPENMP
            workerIdx = omp_get_thread_num();
#endif
            TMaligner *aligner = (workerIdx == 0) ? tmAligner : assignmentAligners[workerIdx - 1];
#pragma omp for schedule(dynamic, 1)
            for (size_t k = 0; k < clusters.size(); k++) {
                Assignment &assignment = results[k];
                assignment = Assignment(searchResult.qResidueLen, searchResult.dbResidueLen);
                for (auto alnIdx : *clusters[k]) {
                    assignment.appendChainToChainAln(searchResult.alnVec[alnIdx]);
                }
                if (!assignment.getTmScore(*aligner)) {
                    continue;
                }
                assignment.updateResultToWriteLines();
                if (!keepCoordinates) {
                    assignment.releaseCoordinates();
                }
                ok[k] = 1;
            }
        }
        for (size_t k = 0; k < clusters.size(); k++) {
            if (ok[k]) {
                assignments.emplace_back(std::move(results[k]));
            }
        }
    }

private:
    IndexReader *q3diDbr;
    IndexReader *t3diDbr;
    DBReader<unsigned int> &alnDbr;
    DBReader<unsigned int> *qCaDbr;
    DBReader<unsigned int> *tCaDbr;
    const unsigned int thread_idx;
    const float minAssignedChainsRatio;
    const int monomerIncludeMode;
    const int nestedThreads;
    std::vector<TMaligner *> workerAligners;
    std::vector<TMaligner *> assignmentAligners;
    unsigned int assignmentAlignerLen = 0;
    TMaligner *tmAligner;
    unsigned int maxChainLen;
    unsigned int maxResLen;
    std::vector<ChainToChainAln> currAlns;
    std::set<cluster_t> finalClusters;
    unsigned int qResLen;

    unsigned int getQueryResidueLength(std::vector<unsigned int> &qChainKeys) const {
        unsigned int qResidueLen = 0;
        size_t qDbId;
        for (auto qChainKey: qChainKeys) {
            qDbId = q3diDbr->sequenceReader->getId(qChainKey);
            // Not accessible
            if (qDbId == NOT_AVAILABLE_CHAIN_KEY)
                return 0;

            qResidueLen += q3diDbr->sequenceReader->getSeqLen(qDbId);
        }
        return qResidueLen;
    }

    unsigned int getDbResidueLength(const std::vector<unsigned int> &dbChainKeys) const {
        unsigned int dbResidueLen = 0;
        size_t tDbId;
        for (auto dbChainKey: dbChainKeys) {
            tDbId = t3diDbr->sequenceReader->getId(dbChainKey);
            // Not accessible
            if (tDbId == NOT_AVAILABLE_CHAIN_KEY)
                return 0;

            dbResidueLen += t3diDbr->sequenceReader->getSeqLen(tDbId);
        }
        return dbResidueLen;
    }

    static void removeCurrAlnLines(const std::vector<unsigned int> &qChainKeys, const std::vector<unsigned int> &dbChainKeys,  alignmentLinesMap_t &alignmentLinesMap) {
        for (auto qChainKey: qChainKeys) {
            for (auto dbChainKey: dbChainKeys) {
                alignmentLinesMap.erase({qChainKey, dbChainKey});
            }
        }
    }

    static bool getQueryAlnResult(unsigned int qChainKey, const std::vector<unsigned int> &dbChainKeys,  const alignmentLinesMap_t &alignmentLinesMap, Matcher::result_t &qAlnResult) {
        for (auto dbChainKey: dbChainKeys) {
            alignmentLinesMap_t::const_iterator alnLineIt = alignmentLinesMap.find({qChainKey, dbChainKey});
            if (alnLineIt == alignmentLinesMap.end() || alnLineIt->second.empty()) {
                continue;
            }
            qAlnResult = Matcher::parseAlignmentRecord(alnLineIt->second.c_str());
            return true;
        }
        return false;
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
        const float threshold = INTERFACE_THRESHOLD;
        const float d2 = threshold * threshold;
        const size_t chainNum = qChainKeys_.size();
        Coordinate16 coords;
        std::vector<std::vector<float>> chainCoords(chainNum);
        std::vector<size_t> chainLens(chainNum);
        for (size_t chainIdx = 0; chainIdx < chainNum; chainIdx++) {
            unsigned int chainKey = qChainKeys_[chainIdx];
            qChainKeyTochainIdx_[chainKey] = chainIdx;
            unsigned int chainDbId = qDbr_->sequenceReader->getId(chainKey);
            char *cadata = qStructDbr_->getData(chainDbId, thread_idx);
            size_t caLength = qStructDbr_->getEntryLen(chainDbId);
            size_t chainLen = qDbr_->sequenceReader->getSeqLen(chainDbId);
            float *chainData = coords.read(cadata, chainLen, caLength);
            chainCoords[chainIdx].assign(chainData, chainData + 3 * chainLen);
            chainLens[chainIdx] = chainLen;
        }
        const float cell = threshold + 1.0f;
        struct CellEntry { uint64_t key; unsigned int chain; unsigned int res; };
        auto cellKey = [](long x, long y, long z) {
            const long off = 1L << 20;
            return ((uint64_t)(x + off) << 42) | ((uint64_t)(y + off) << 21) | (uint64_t)(z + off);
        };
        std::vector<CellEntry> entries;
        for (size_t c = 0; c < chainNum; c++) {
            const std::vector<float> &cc = chainCoords[c];
            const size_t L = chainLens[c];
            for (size_t r = 0; r < L; r++) {
                long gx = (long) std::floor(cc[r] / cell), gy = (long) std::floor(cc[L + r] / cell), gz = (long) std::floor(cc[2 * L + r] / cell);
                entries.push_back({cellKey(gx, gy, gz), (unsigned int) c, (unsigned int) r});
            }
        }
        std::sort(entries.begin(), entries.end(), [](const CellEntry &a, const CellEntry &b) {
            if (a.key != b.key) return a.key < b.key;
            if (a.chain != b.chain) return a.chain < b.chain;
            return a.res < b.res;
        });
        auto findCell = [&](uint64_t key) {
            CellEntry probe = {key, 0, 0};
            auto lo = std::lower_bound(entries.begin(), entries.end(), probe, [](const CellEntry &a, const CellEntry &b) { return a.key < b.key; });
            auto hi = lo;
            while (hi != entries.end() && hi->key == key) ++hi;
            return std::make_pair(lo, hi);
        };
        std::vector<std::pair<unsigned int, unsigned int>> touches;
        std::vector<unsigned int> otherChains;
        for (size_t chainIdx = 0; chainIdx < chainNum; chainIdx++) {
            const std::vector<float> &c1 = chainCoords[chainIdx];
            const size_t L1 = chainLens[chainIdx];
            touches.clear();
            for (size_t res1 = 0; res1 < L1; res1++) {
                const float x = c1[res1], y = c1[L1 + res1], z = c1[2 * L1 + res1];
                long gx = (long) std::floor(x / cell), gy = (long) std::floor(y / cell), gz = (long) std::floor(z / cell);
                otherChains.clear();
                for (long ox = -1; ox <= 1; ox++) {
                    for (long oy = -1; oy <= 1; oy++) {
                        for (long oz = -1; oz <= 1; oz++) {
                            auto range = findCell(cellKey(gx + ox, gy + oy, gz + oz));
                            for (auto it = range.first; it != range.second; ++it) {
                                if (it->chain == chainIdx) continue;
                                const std::vector<float> &c2 = chainCoords[it->chain];
                                const size_t L2 = chainLens[it->chain];
                                float dist = BasicFunction::dist(x, y, z, c2[it->res], c2[L2 + it->res], c2[2 * L2 + it->res]);
                                if (dist < d2) {
                                    otherChains.push_back(it->chain);
                                }
                            }
                        }
                    }
                }
                std::sort(otherChains.begin(), otherChains.end());
                otherChains.erase(std::unique(otherChains.begin(), otherChains.end()), otherChains.end());
                for (unsigned int other : otherChains) {
                    touches.emplace_back(other, (unsigned int) res1);
                }
            }
            std::sort(touches.begin(), touches.end());
            qInterfaceVec_[chainIdx].reserve(touches.size());
            for (const auto &t : touches) {
                qInterfaceVec_[chainIdx].push_back(t.second);
            }
        }
    }
    bool evaluateAssignment(
        Assignment &assignment,
        chainKeyToComplexId_t &dbChainKeyToComplexIdMap,
        complexIdToChainKeys_t &dbComplexIdToChainKeysMap,
        unsigned int &tComplexIdOut,
        float &adjustAlnLenOut
    ) 
    {
        unsigned int tComplexId = 0;
        unsigned int qalnlen = 0;
        unsigned int talnlen = 0;
        float adjustAlnLen = 0;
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
            return false;

        unsigned int dbChainNum = 0;

        for (size_t i = 0; i < alnChainNum; i++) {

            const unsigned int &qKey = assignment.chainToChainResults[i].first;
            std::string resultToWrite = assignment.chainToChainResults[i].second+"\t"+assignment.assignmentResult+"\t"+std::to_string(assignment.assignmentId);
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
            return false;
        } else if (par_.covMode == Parameters::COV_MODE_TARGET && assignment.dbTmScore < par_.filtMultTmThr) {
            return false;
        } else if (par_.covMode == Parameters::COV_MODE_QUERY && assignment.qTmScore < par_.filtMultTmThr) {
            return false;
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
            return false;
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
            float qD0 = tmD0(qChainLengths[qidx]);
            float dbD0 = tmD0(dbChainLengths[qidx]);
            float qD02 = qD0*qD0;
            float dbD02 = dbD0*dbD0;
            float qTmSum = 0;
            float dbTmSum = 0;
            for (unsigned int ci=0; ci<qmatchLen; ci++) {
                float xa_x = assignment.qCaXVec[matchLen + ci];
                float xa_y = assignment.qCaYVec[matchLen + ci];
                float xa_z = assignment.qCaZVec[matchLen + ci];
                float ya_x = tmt.x[ci];
                float ya_y = tmt.y[ci];
                float ya_z = tmt.z[ci];
                float di = BasicFunction::dist(xa_x, xa_y, xa_z, ya_x, ya_y, ya_z);
                qTmSum += 1/(1+di/qD02);
                dbTmSum += 1/(1+di/dbD02);
            }
            float qTmScore = qTmSum / qChainLengths[qidx];
            float dbTmScore = dbTmSum / dbChainLengths[qidx];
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
                    return false;
                }
                for (size_t qidx = 0; qidx < alnChainNum; qidx++) {
                    if(qTMscores[qidx] < par_.filtChainTmThr) {
                        return false;
                    }
                    if(dbTMscores[qidx] < par_.filtChainTmThr) {
                        return false;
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
                    return false;
                }
            } else if (par_.covMode == Parameters::COV_MODE_QUERY) {
                for (size_t qidx = 0; qidx < alnChainNum; qidx++) {
                    if (qTMscores[qidx]>= par_.filtChainTmThr) {
                    chainpassNum++; 
                    }
                }
                if(chainpassNum < par_.minAlignedChains) {
                    return false;
                }
            }
        }
        
        // interface-lddt, only check if aligned chains > 1
        // if the interface lddt parameter is set and aligned chain num ==1, then this assignment doesn't pass
        // if the interface lddt parameter isn't set, interfacelddt is printed out as 0 if aligned chain num ==1
        // if aligned chain num > 1, always calculate}
        float interfaceLddt = 0;
        if (alnChainNum == 1 && par_.filtInterfaceLddtThr > 0) {
            return false;
        } else if (alnChainNum > 1) {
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
                    return false;
                }
            } else if (par_.filtInterfaceLddtThr > 0) {
                return false;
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

        tComplexIdOut = tComplexId;
        adjustAlnLenOut = adjustAlnLen;
        return true;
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
    unsigned int maxDbChainKey = 0;
    for (chainKeyToComplexId_t::const_iterator it = dbChainKeyToComplexIdMap.begin(); it != dbChainKeyToComplexIdMap.end(); ++it) {
        maxDbChainKey = std::max(maxDbChainKey, it->first);
    }
    std::vector<unsigned int> dbComplexSlotToId(dbComplexIndices.begin(), dbComplexIndices.end());
    std::map<unsigned int, unsigned int> dbComplexIdToSlot;
    for (size_t slot = 0; slot < dbComplexSlotToId.size(); slot++) {
        dbComplexIdToSlot.emplace(dbComplexSlotToId[slot], (unsigned int) slot);
    }
    std::vector<unsigned int> dbChainKeyToComplexSlotVec(static_cast<size_t>(maxDbChainKey) + 1, NOT_AVAILABLE_CHAIN_KEY);
    for (chainKeyToComplexId_t::const_iterator it = dbChainKeyToComplexIdMap.begin(); it != dbChainKeyToComplexIdMap.end(); ++it) {
        std::map<unsigned int, unsigned int>::const_iterator slotIt = dbComplexIdToSlot.find(it->second);
        if (slotIt != dbComplexIdToSlot.end()) {
            dbChainKeyToComplexSlotVec[it->first] = slotIt->second;
        }
    }
    const bool useFilter = (par.filtMultTmThr + par.filtChainTmThr + par.filtInterfaceLddtThr > 0);
    spareThreads = 0;
    Debug::Progress progress(qComplexIndices.size());
#ifdef OPENMP
    omp_set_max_active_levels(2);
#endif

#pragma omp parallel
    {
        unsigned int thread_idx = 0;
        Coordinate16 qcoords;
        Coordinate16 tcoords;
        Matcher::result_t res;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        resultToWrite_t resultToWrite;
        resultToWrite_t currentResultToWrite;
        alignmentLinesMap_t alignmentLinesMap;
        std::vector<unsigned int> dbComplexIds;
        std::vector<unsigned int> dbComplexSeenEpoch(dbComplexSlotToId.size(), 0);
        unsigned int dbComplexEpoch = 0;
        SearchResult searchResult;
        std::vector<Assignment> assignments;
        std::map<unsigned int, std::pair<Assignment, float>> tCompBestAssignment;
        ComplexScorer complexScorer(q3DiDbr, t3DiDbr, alnDbr, qCaDbr, tCaDbr, thread_idx, minAssignedChainsRatio, monomerIncludeMode, par.threads);
#pragma omp for schedule(dynamic, 1) nowait
        // for each q complex
        for (size_t qCompIdx = 0; qCompIdx < qComplexIndices.size(); qCompIdx++) {
            unsigned int qComplexId = qComplexIndices[qCompIdx];
            std::vector<unsigned int> &qChainKeys = qComplexIdToChainKeysMap.at(qComplexId);
            if (monomerIncludeMode == SKIP_MONOMERS && qChainKeys.size() < MULTIPLE_CHAINED_COMPLEX) {
                for (size_t qChainKeyIdx = 0; qChainKeyIdx < qChainKeys.size(); qChainKeyIdx++) {
                    resultWriter.writeData("", 0, qChainKeys[qChainKeyIdx], thread_idx);
                }
                progress.updateProgress();
                continue;
            }
            // read the search file only once
            dbComplexIds.clear();
            dbComplexEpoch++;
            complexScorer.getSearchResultLinesMap(qChainKeys, alignmentLinesMap, dbChainKeyToComplexSlotVec, dbComplexSlotToId, dbComplexIds, dbComplexSeenEpoch, dbComplexEpoch);
            if (alignmentLinesMap.empty()) {
                for (size_t qChainKeyIdx = 0; qChainKeyIdx < qChainKeys.size(); qChainKeyIdx++) {
                    resultWriter.writeData("", 0, qChainKeys[qChainKeyIdx], thread_idx);
                }
                continue;
            }
            ComplexFilter filter(qChainKeys, q3DiDbr, qCaDbr, par, thread_idx);
            if (useFilter) {
                filter.computeInterfaceRegion();
            }
            // for each db complex
            for (size_t dbIdx = 0; dbIdx < dbComplexIds.size(); dbIdx++) {
                unsigned int dbComplexId = dbComplexIds[dbIdx];
                std::vector<unsigned int> &dbChainKeys = dbComplexIdToChainKeysMap.at(dbComplexId);
                complexScorer.getSearchResultByDbComplex(qComplexId, dbComplexId, qChainKeys, dbChainKeys, alignmentLinesMap, searchResult);
                if (searchResult.alnVec.empty()) {
                    continue;
                }
                const size_t firstNew = assignments.size();
                complexScorer.getAssignments(searchResult, assignments, useFilter);
                if (useFilter) {
                    for (size_t k = firstNew; k < assignments.size(); k++) {
                        Assignment &assignment = assignments[k];
                        assignment.filterPassed = filter.evaluateAssignment(assignment, dbChainKeyToComplexIdMap, dbComplexIdToChainKeysMap, assignment.filterTComplexId, assignment.filterAdjustAlnLen);
                        assignment.releaseCoordinates();
                    }
                }
                searchResult.clear();
            }
            SORT_SERIAL(assignments.begin(), assignments.end(), compareAssignment);
            // Filter when multimercluster OR filtering paramters are set by user.
            if (useFilter) {
                // for each assignment, filter
                for (unsigned int assignmentId = 0; assignmentId < assignments.size(); assignmentId++){
                    Assignment &assignment = assignments[assignmentId];
                    assignment.assignmentId = assignmentId;
                    if (!assignment.filterPassed) {
                        continue;
                    }
                    auto it = tCompBestAssignment.find(assignment.filterTComplexId);
                    if (it == tCompBestAssignment.end() || assignment.filterAdjustAlnLen > it->second.second) {
                        tCompBestAssignment[assignment.filterTComplexId] = {assignment, assignment.filterAdjustAlnLen};
                    }
                }
                for (size_t qChainKeyIdx = 0; qChainKeyIdx < qChainKeys.size(); qChainKeyIdx++) {
                    resultToWrite.clear();
                    unsigned int & qKey = qChainKeys[qChainKeyIdx];
                    for(const auto &pair : tCompBestAssignment) {
                        const Assignment &assignment = pair.second.first;
                        currentResultToWrite.clear();
                        assignment.getChainToChainResult(qKey, currentResultToWrite);
                        if (currentResultToWrite.empty()) {
                            continue;
                        }
                        getResult(resultToWrite, currentResultToWrite, assignment);
                    }   
                    resultWriter.writeData(resultToWrite.c_str(), resultToWrite.length(), qKey, thread_idx);
                }
            } else {
                // for each assignment
                for (unsigned int assignmentId = 0; assignmentId < assignments.size(); assignmentId++){
                    Assignment &assignment = assignments[assignmentId];
                    assignment.assignmentId = assignmentId;
                }
                for (size_t qChainKeyIdx = 0; qChainKeyIdx < qChainKeys.size(); qChainKeyIdx++) {
                    resultToWrite.clear();
                    unsigned int & qKey = qChainKeys[qChainKeyIdx];
                    for (unsigned int assignmentId = 0; assignmentId < assignments.size(); assignmentId++){
                        Assignment &assignment = assignments[assignmentId];
                        // --min-aligned-chains is applied even without the filtering parameters
                        if (assignment.chainToChainResults.size() < (size_t)par.minAlignedChains) {
                            continue;
                        }
                        currentResultToWrite.clear();
                        assignment.getChainToChainResult(qKey, currentResultToWrite);
                        if (currentResultToWrite.empty()) {
                            continue;
                        }
                        getResult(resultToWrite, currentResultToWrite, assignment);
                    }   
                    resultWriter.writeData(resultToWrite.c_str(), resultToWrite.length(), qKey, thread_idx);
                }
            }

            alignmentLinesMap.clear();
            dbComplexIds.clear();
            assignments.clear();
            currentResultToWrite.clear();
            resultToWrite.clear();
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
