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
#include <cfloat>
#include <limits>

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

    void dropInvalid(int MonomerIncludeMode) {
        if (dbResidueLen == 0)
            alnVec.clear();

        if (MonomerIncludeMode == SKIP_MONOMERS && dbChainKeys.size() < MULTIPLE_CHAINED_COMPLEX)
            alnVec.clear();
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

static void jacobi4x4(double a[4][4], double vec[4][4], double val[4]) {
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            vec[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int sweep = 0; sweep < 50; sweep++) {
        double off = 0.0;
        for (int i = 0; i < 4; i++) {
            for (int j = i + 1; j < 4; j++) {
                off += a[i][j] * a[i][j];
            }
        }
        if (off < 1e-24) {
            break;
        }
        for (int p = 0; p < 4; p++) {
            for (int q = p + 1; q < 4; q++) {
                if (std::fabs(a[p][q]) < 1e-300) {
                    continue;
                }
                double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                double c = 1.0 / std::sqrt(t * t + 1.0);
                double s = t * c;
                for (int k = 0; k < 4; k++) {
                    double akp = a[k][p];
                    double akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < 4; k++) {
                    double apk = a[p][k];
                    double aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for (int k = 0; k < 4; k++) {
                    double vkp = vec[k][p];
                    double vkq = vec[k][q];
                    vec[k][p] = c * vkp - s * vkq;
                    vec[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    for (int i = 0; i < 4; i++) {
        val[i] = a[i][i];
    }
}

struct RigidTransform {
    float R[9];
    float T[3];

    inline void apply(float x, float y, float z, float &ox, float &oy, float &oz) const {
        ox = R[0] * x + R[1] * y + R[2] * z + T[0];
        oy = R[3] * x + R[4] * y + R[5] * z + T[1];
        oz = R[6] * x + R[7] * y + R[8] * z + T[2];
    }
};

struct SuperpositionFit {
    double sa[3], sb[3], S[3][3];
    double wsum;
    size_t cnt;

    SuperpositionFit() {
        clear();
    }

    void clear() {
        cnt = 0;
        wsum = 0.0;
        for (int i = 0; i < 3; i++) {
            sa[i] = sb[i] = 0.0;
            for (int j = 0; j < 3; j++) {
                S[i][j] = 0.0;
            }
        }
    }

    inline void add(float ax, float ay, float az, float bx, float by, float bz, double w = 1.0) {
        const double a[3] = {ax, ay, az};
        const double b[3] = {bx, by, bz};
        for (int x = 0; x < 3; x++) {
            sa[x] += w * a[x];
            sb[x] += w * b[x];
            for (int y = 0; y < 3; y++) {
                S[x][y] += w * a[x] * b[y];
            }
        }
        wsum += w;
        cnt++;
    }

    bool solve(RigidTransform &tr) const {
        if (cnt < 3 || !(wsum > 0.0)) {
            return false;
        }
        double ca[3], cb[3];
        for (int d = 0; d < 3; d++) {
            ca[d] = sa[d] / wsum;
            cb[d] = sb[d] / wsum;
        }
        double C[3][3];
        for (int x = 0; x < 3; x++) {
            for (int y = 0; y < 3; y++) {
                C[x][y] = S[x][y] - wsum * ca[x] * cb[y];
            }
        }
        double N[4][4] = {
            {C[0][0] + C[1][1] + C[2][2], C[1][2] - C[2][1], C[2][0] - C[0][2], C[0][1] - C[1][0]},
            {C[1][2] - C[2][1], C[0][0] - C[1][1] - C[2][2], C[0][1] + C[1][0], C[2][0] + C[0][2]},
            {C[2][0] - C[0][2], C[0][1] + C[1][0], -C[0][0] + C[1][1] - C[2][2], C[1][2] + C[2][1]},
            {C[0][1] - C[1][0], C[2][0] + C[0][2], C[1][2] + C[2][1], -C[0][0] - C[1][1] + C[2][2]}
        };
        double vec[4][4], val[4];
        jacobi4x4(N, vec, val);
        int best = 0;
        for (int i = 1; i < 4; i++) {
            if (val[i] > val[best]) {
                best = i;
            }
        }
        double q0 = vec[0][best], q1 = vec[1][best], q2 = vec[2][best], q3 = vec[3][best];
        double qn = std::sqrt(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3);
        if (!(qn > 0.0)) {
            return false;
        }
        q0 /= qn; q1 /= qn; q2 /= qn; q3 /= qn;
        const double Rd[9] = {
            q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2),
            2 * (q1 * q2 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q0 * q1),
            2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3
        };
        for (int i = 0; i < 9; i++) {
            tr.R[i] = (float) Rd[i];
        }
        for (int i = 0; i < 3; i++) {
            tr.T[i] = (float) (cb[i] - (Rd[i * 3] * ca[0] + Rd[i * 3 + 1] * ca[1] + Rd[i * 3 + 2] * ca[2]));
        }
        return true;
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

struct AssignmentCandidate {
    cluster_t mapping;
    RigidTransform tr;
    bool hasTransform = false;
};

class ChainAssigner {
public:
    ChainAssigner(SearchResult &searchResult, std::set<cluster_t> &finalClusters, float minCov, int threads,
                  int minAlignedChains, std::vector<AssignmentCandidate> *candidates = NULL)
        : searchResult(searchResult), finalClusters(finalClusters), threads(std::max(1, threads)),
          minAlignedChains(std::max(0, minAlignedChains)), candidates(candidates) {
        minimumClusterSize = std::ceil((float) searchResult.qChainKeys.size() * minCov);
        maximumClusterSize = std::min(searchResult.qChainKeys.size(), searchResult.dbChainKeys.size());
        const double normLen = std::min(searchResult.qResidueLen, searchResult.dbResidueLen);
        const double d0 = ((normLen <= 19) ? 0.168 : (1.24 * pow(normLen - 15.0, 1.0 / 3) - 1.8)) + 0.8;
        const double scoreD8 = 1.5 * pow(normLen, 0.3) + 3.5;
        invD02 = 1.0 / (d0 * d0);
        scoreD8Sq = scoreD8 * scoreD8;
        const double d0Search = std::min(8.0, std::max(4.5, d0));
        searchCutSq = (d0Search + 1.0) * (d0Search + 1.0);
    }

    void setChainTmSeeding(float thr, int covMode) {
        chainTmThr = thr;
        chainTmCovMode = covMode;
    }

    bool getAlnClusters() {
        indexChains();
        // if Query or Target is a Monomer Complex.
        if (std::min(searchResult.qChainKeys.size(), searchResult.dbChainKeys.size()) < MULTIPLE_CHAINED_COMPLEX) {
            if (minimumClusterSize < MULTIPLE_CHAINED_COMPLEX && !searchResult.alnVec.empty()) {
                assign(true);
            }
            return !finalClusters.empty();
        }
        if (!enoughChainsAligned()) {
            searchResult.alnVec.clear();
            return false;
        }
        if (searchResult.alnVec.size() <= maximumClusterSize) {
            if (searchResult.alnVec.size() < minimumClusterSize) {
                return false;
            }
            if (!hasChainRedundancy()) {
                cluster_t all(searchResult.alnVec.size());
                for (size_t i = 0; i < all.size(); i++) {
                    all[i] = (unsigned int) i;
                }
                finalClusters.insert(all);
                if (candidates != NULL) {
                    AssignmentCandidate c;
                    c.mapping = all;
                    candidates->push_back(c);
                }
                return true;
            }
        }
        assign();
        return !finalClusters.empty();
    }

private:

    SearchResult &searchResult;
    std::set<cluster_t> &finalClusters;
    const int threads;
    const unsigned int minAlignedChains;
    std::vector<AssignmentCandidate> *candidates;
    float chainTmThr = 0.0f;
    int chainTmCovMode = 0;
    unsigned int minimumClusterSize;
    unsigned int maximumClusterSize;
    double invD02;
    double scoreD8Sq;
    double searchCutSq;
    size_t numQ = 0, numT = 0;

    std::vector<float> qCen, tCen;
    std::vector<float> radius;
    std::vector<unsigned int> qIdx, tIdx;
    std::vector<unsigned int> qLen, tLen;

    struct Entry {
        double value;
        unsigned int idx;
        bool exact;
        bool operator<(const Entry &o) const {
            if (value != o.value) {
                return value < o.value;
            }
            if (idx != o.idx) {
                return idx > o.idx;
            }
            return exact < o.exact;
        }
    };
    struct Scratch {
        std::vector<Entry> heap;
        std::vector<unsigned char> qUsed, tUsed;
        cluster_t picked;
    };

    bool hasChainRedundancy() const {
        return numQ < searchResult.alnVec.size() || numT < searchResult.alnVec.size();
    }

    bool enoughChainsAligned() const {
        return std::min(numQ, numT) >= minimumClusterSize;
    }

    static size_t denseIndex(const std::vector<unsigned int> &keys, std::vector<unsigned int> &idx) {
        std::vector<unsigned int> sorted(keys);
        std::sort(sorted.begin(), sorted.end());
        sorted.erase(std::unique(sorted.begin(), sorted.end()), sorted.end());
        std::vector<unsigned int> remap(sorted.size(), UINT_MAX);
        unsigned int next = 0;
        idx.resize(keys.size());
        for (size_t i = 0; i < keys.size(); i++) {
            const size_t r = std::lower_bound(sorted.begin(), sorted.end(), keys[i]) - sorted.begin();
            if (remap[r] == UINT_MAX) {
                remap[r] = next++;
            }
            idx[i] = remap[r];
        }
        return sorted.size();
    }

    void indexChains() {
        const size_t n = searchResult.alnVec.size();
        std::vector<unsigned int> qKeys(n), tKeys(n);
        for (size_t i = 0; i < n; i++) {
            qKeys[i] = searchResult.alnVec[i].qChain.chainKey;
            tKeys[i] = searchResult.alnVec[i].dbChain.chainKey;
        }
        numQ = denseIndex(qKeys, qIdx);
        numT = denseIndex(tKeys, tIdx);
    }

    void prepare() {
        const size_t n = searchResult.alnVec.size();
        qCen.assign(3 * n, 0.0f);
        tCen.assign(3 * n, 0.0f);
        radius.assign(n, 0.0f);
        qLen.resize(n);
        tLen.resize(n);
        for (size_t i = 0; i < n; i++) {
            const ChainToChainAln &aln = searchResult.alnVec[i];
            const size_t m = aln.qChain.caVecX.size();
            qLen[i] = aln.qLen;
            tLen[i] = aln.dbLen;
            double s[6] = {0, 0, 0, 0, 0, 0};
            for (size_t r = 0; r < m; r++) {
                s[0] += aln.qChain.caVecX[r]; s[1] += aln.qChain.caVecY[r]; s[2] += aln.qChain.caVecZ[r];
                s[3] += aln.dbChain.caVecX[r]; s[4] += aln.dbChain.caVecY[r]; s[5] += aln.dbChain.caVecZ[r];
            }
            const double inv = (m > 0) ? 1.0 / m : 0.0;
            for (int d = 0; d < 3; d++) {
                qCen[3 * i + d] = (float) (s[d] * inv);
                tCen[3 * i + d] = (float) (s[3 + d] * inv);
            }
            float rq = 0.0f, rt = 0.0f;
            for (size_t r = 0; r < m; r++) {
                const float qx = aln.qChain.caVecX[r] - qCen[3 * i], qy = aln.qChain.caVecY[r] - qCen[3 * i + 1], qz = aln.qChain.caVecZ[r] - qCen[3 * i + 2];
                const float tx = aln.dbChain.caVecX[r] - tCen[3 * i], ty = aln.dbChain.caVecY[r] - tCen[3 * i + 1], tz = aln.dbChain.caVecZ[r] - tCen[3 * i + 2];
                rq = std::max(rq, qx * qx + qy * qy + qz * qz);
                rt = std::max(rt, tx * tx + ty * ty + tz * tz);
            }
            radius[i] = std::sqrt(rq) + std::sqrt(rt) + 1e-3f;
        }
    }

    double term(double d2) const {
        return (d2 < scoreD8Sq) ? 1.0 / (1.0 + d2 * invD02) : 0.0;
    }

    double contribution(size_t i, const RigidTransform &tr) const {
        const ChainToChainAln &aln = searchResult.alnVec[i];
        double sum = 0.0;
        for (size_t r = 0; r < aln.qChain.caVecX.size(); r++) {
            float x, y, z;
            tr.apply(aln.dbChain.caVecX[r], aln.dbChain.caVecY[r], aln.dbChain.caVecZ[r], x, y, z);
            x -= aln.qChain.caVecX[r];
            y -= aln.qChain.caVecY[r];
            z -= aln.qChain.caVecZ[r];
            sum += term(x * x + y * y + z * z);
        }
        return sum;
    }

    double contributionBound(size_t i, const RigidTransform &tr) const {
        float x, y, z;
        tr.apply(tCen[3 * i], tCen[3 * i + 1], tCen[3 * i + 2], x, y, z);
        x -= qCen[3 * i];
        y -= qCen[3 * i + 1];
        z -= qCen[3 * i + 2];
        const float d = std::max(0.0f, std::sqrt(x * x + y * y + z * z) - radius[i]);
        return searchResult.alnVec[i].qChain.caVecX.size() * term((double) d * d);
    }

    double mapChains(const RigidTransform &tr, Scratch &sc, cluster_t &picked) const {
        const size_t n = searchResult.alnVec.size();
        std::vector<Entry> &heap = sc.heap;
        sc.qUsed.assign(numQ, 0);
        sc.tUsed.assign(numT, 0);
        heap.clear();
        for (size_t i = 0; i < n; i++) {
            heap.push_back({contributionBound(i, tr), (unsigned int) i, false});
        }
        std::make_heap(heap.begin(), heap.end());
        picked.clear();
        double total = 0.0;
        size_t freeQ = numQ, freeT = numT;
        while (!heap.empty() && freeQ > 0 && freeT > 0) {
            std::pop_heap(heap.begin(), heap.end());
            const Entry e = heap.back();
            heap.pop_back();
            if (e.value <= 0.0) {
                break;
            }
            if (sc.qUsed[qIdx[e.idx]] || sc.tUsed[tIdx[e.idx]]) {
                continue;
            }
            if (!e.exact) {
                heap.push_back({contribution(e.idx, tr), e.idx, true});
                std::push_heap(heap.begin(), heap.end());
                continue;
            }
            sc.qUsed[qIdx[e.idx]] = 1;
            sc.tUsed[tIdx[e.idx]] = 1;
            freeQ--;
            freeT--;
            picked.push_back(e.idx);
            total += e.value;
        }
        std::sort(picked.begin(), picked.end());
        return total;
    }

    bool refit(const cluster_t &picked, const RigidTransform &tr, RigidTransform &out) const {
        SuperpositionFit fit;
        for (unsigned int i : picked) {
            const ChainToChainAln &aln = searchResult.alnVec[i];
            for (size_t r = 0; r < aln.qChain.caVecX.size(); r++) {
                float x, y, z;
                tr.apply(aln.dbChain.caVecX[r], aln.dbChain.caVecY[r], aln.dbChain.caVecZ[r], x, y, z);
                const float dx = x - aln.qChain.caVecX[r];
                const float dy = y - aln.qChain.caVecY[r];
                const float dz = z - aln.qChain.caVecZ[r];
                const float w = (float) term(dx * dx + dy * dy + dz * dz);
                fit.add(aln.dbChain.caVecX[r], aln.dbChain.caVecY[r], aln.dbChain.caVecZ[r],
                        aln.qChain.caVecX[r], aln.qChain.caVecY[r], aln.qChain.caVecZ[r], w * w);
            }
        }
        return fit.solve(out);
    }

    void seedTransform(size_t i, RigidTransform &tr) const {
        const double *u = searchResult.alnVec[i].superposition;
        for (int k = 0; k < 9; k++) {
            tr.R[k] = (float) u[k];
        }
        for (int k = 0; k < 3; k++) {
            tr.T[k] = (float) u[9 + k];
        }
    }

    struct SeedResult {
        double score = -1.0;
        cluster_t mapping;
        RigidTransform tr;
        bool tooSmall = false;
    };

    RigidTransform refineLikeTmAlign(const cluster_t &mapping, const RigidTransform &start) const {
        RigidTransform tr = start, best = start, next;
        double bestScore = -1.0;
        std::vector<unsigned char> inCut, prevCut;
        for (int it = 0; it < 20; it++) {
            SuperpositionFit fit;
            double score = 0.0;
            inCut.clear();
            for (unsigned int i : mapping) {
                const ChainToChainAln &aln = searchResult.alnVec[i];
                for (size_t r = 0; r < aln.qChain.caVecX.size(); r++) {
                    float x, y, z;
                    tr.apply(aln.dbChain.caVecX[r], aln.dbChain.caVecY[r], aln.dbChain.caVecZ[r], x, y, z);
                    x -= aln.qChain.caVecX[r];
                    y -= aln.qChain.caVecY[r];
                    z -= aln.qChain.caVecZ[r];
                    const double d2 = x * x + y * y + z * z;
                    score += term(d2);
                    const bool close = d2 < searchCutSq;
                    inCut.push_back(close);
                    if (close) {
                        fit.add(aln.dbChain.caVecX[r], aln.dbChain.caVecY[r], aln.dbChain.caVecZ[r],
                                aln.qChain.caVecX[r], aln.qChain.caVecY[r], aln.qChain.caVecZ[r]);
                    }
                }
            }
            if (score > bestScore) {
                bestScore = score;
                best = tr;
            }
            if (inCut == prevCut || !fit.solve(next)) {
                break;
            }
            prevCut.swap(inCut);
            tr = next;
        }
        return best;
    }

    void runSeed(unsigned int s, Scratch &sc, SeedResult &res) const {
        RigidTransform tr, next;
        seedTransform(s, tr);
        res.score = -1.0;
        res.mapping.clear();
        while (true) {
            const double score = mapChains(tr, sc, sc.picked);
            if (score <= res.score) {
                break;
            }
            res.score = score;
            res.mapping = sc.picked;
            res.tr = tr;
            if (!refit(sc.picked, tr, next)) {
                break;
            }
            tr = next;
        }
    }

    void runSeeds(const std::vector<unsigned int> &seeds, std::vector<SeedResult> &results) const {
        const unsigned int minSize = std::max({1u, minimumClusterSize, minAlignedChains});
        const int extra = claimSpareThreads(std::min(threads, (int) seeds.size()) - 1);
        results.assign(seeds.size(), SeedResult());
#pragma omp parallel num_threads(1 + extra)
        {
            Scratch sc;
#pragma omp for schedule(dynamic, 1)
            for (size_t k = 0; k < seeds.size(); k++) {
                SeedResult &r = results[k];
                runSeed(seeds[k], sc, r);
                r.tooSmall = (r.mapping.size() < minSize);
            }
        }
        releaseSpareThreads(extra);
    }

    bool disjoint(const cluster_t &a, const cluster_t &b, std::vector<unsigned char> &qMark, std::vector<unsigned char> &tMark) const {
        for (unsigned int i : a) {
            qMark[qIdx[i]] = 1;
            tMark[tIdx[i]] = 1;
        }
        bool qShared = false, tShared = false;
        for (unsigned int i : b) {
            qShared |= (qMark[qIdx[i]] != 0);
            tShared |= (tMark[tIdx[i]] != 0);
        }
        for (unsigned int i : a) {
            qMark[qIdx[i]] = 0;
            tMark[tIdx[i]] = 0;
        }
        return !qShared || !tShared;
    }

    void chainTms(size_t i, const RigidTransform &tr, float &qTm, float &tTm) const {
        const ChainToChainAln &aln = searchResult.alnVec[i];
        const double qD0 = tmD0(qLen[i]), tD0 = tmD0(tLen[i]);
        const double qInv = 1.0 / (qD0 * qD0), tInv = 1.0 / (tD0 * tD0);
        double qs = 0.0, ts = 0.0;
        for (size_t r = 0; r < aln.qChain.caVecX.size(); r++) {
            float x, y, z;
            tr.apply(aln.dbChain.caVecX[r], aln.dbChain.caVecY[r], aln.dbChain.caVecZ[r], x, y, z);
            x -= aln.qChain.caVecX[r];
            y -= aln.qChain.caVecY[r];
            z -= aln.qChain.caVecZ[r];
            const double d2 = x * x + y * y + z * z;
            qs += 1.0 / (1.0 + d2 * qInv);
            ts += 1.0 / (1.0 + d2 * tInv);
        }
        qTm = (qLen[i] > 0) ? (float) (qs / qLen[i]) : 0.0f;
        tTm = (tLen[i] > 0) ? (float) (ts / tLen[i]) : 0.0f;
    }

    template <typename Cover>
    void seedUntried(std::vector<SeedResult> &results, std::vector<unsigned char> &covered, Cover &cover) const {
        const size_t n = searchResult.alnVec.size();
        std::vector<unsigned int> rest;
        for (size_t i = 0; i < n; i++) {
            if (!covered[i]) {
                rest.push_back((unsigned int) i);
            }
        }
        std::stable_sort(rest.begin(), rest.end(), [&](unsigned int a, unsigned int b) {
            return searchResult.alnVec[a].tmScore > searchResult.alnVec[b].tmScore;
        });
        const size_t batchSize = (size_t) threads;
        std::vector<unsigned int> seeds;
        std::vector<SeedResult> batchResults;
        size_t pos = 0;
        while (true) {
            seeds.clear();
            for (; pos < rest.size() && seeds.size() < batchSize; pos++) {
                if (!covered[rest[pos]]) {
                    seeds.push_back(rest[pos]);
                }
            }
            if (seeds.empty()) {
                break;
            }
            runSeeds(seeds, batchResults);
            for (size_t k = 0; k < seeds.size(); k++) {
                if (covered[seeds[k]]) {
                    continue;
                }
                covered[seeds[k]] = 1;
                cover(batchResults[k]);
                results.push_back(std::move(batchResults[k]));
            }
        }
    }

    template <typename Cover>
    void seedBadChains(std::vector<SeedResult> &results, std::vector<unsigned char> &covered, Cover &cover) const {
        const size_t n = searchResult.alnVec.size();
        size_t best = results.size();
        for (size_t k = 0; k < results.size(); k++) {
            if (!results[k].tooSmall && (best == results.size() || results[k].score > results[best].score)) {
                best = k;
            }
        }
        std::vector<unsigned char> qBad(numQ), tBad(numT);
        std::vector<unsigned int> seeds;
        std::vector<int> bestOfQ(numQ), bestOfT(numT);
        while (best < results.size()) {
            std::fill(qBad.begin(), qBad.end(), 0);
            std::fill(tBad.begin(), tBad.end(), 0);
            const SeedResult &r = results[best];
            for (unsigned int i : r.mapping) {
                float qTm, tTm;
                chainTms(i, r.tr, qTm, tTm);
                const bool good = (chainTmCovMode == Parameters::COV_MODE_TARGET) ? (tTm >= chainTmThr)
                                : (chainTmCovMode == Parameters::COV_MODE_QUERY) ? (qTm >= chainTmThr)
                                : (qTm >= chainTmThr && tTm >= chainTmThr);
                if (!good) {
                    qBad[qIdx[i]] = 1;
                    tBad[tIdx[i]] = 1;
                }
            }
            std::fill(bestOfQ.begin(), bestOfQ.end(), -1);
            std::fill(bestOfT.begin(), bestOfT.end(), -1);
            for (size_t i = 0; i < n; i++) {
                if (covered[i]) {
                    continue;
                }
                const float tm = searchResult.alnVec[i].tmScore;
                if (qBad[qIdx[i]]) {
                    int &bq = bestOfQ[qIdx[i]];
                    if (bq < 0 || tm > searchResult.alnVec[bq].tmScore) {
                        bq = (int) i;
                    }
                }
                if (tBad[tIdx[i]]) {
                    int &bt = bestOfT[tIdx[i]];
                    if (bt < 0 || tm > searchResult.alnVec[bt].tmScore) {
                        bt = (int) i;
                    }
                }
            }
            seeds.clear();
            for (int b : bestOfQ) {
                if (b >= 0) {
                    seeds.push_back((unsigned int) b);
                }
            }
            for (int b : bestOfT) {
                if (b >= 0) {
                    seeds.push_back((unsigned int) b);
                }
            }
            if (seeds.empty()) {
                break;
            }
            std::sort(seeds.begin(), seeds.end());
            seeds.erase(std::unique(seeds.begin(), seeds.end()), seeds.end());
            std::vector<SeedResult> round;
            runSeeds(seeds, round);
            for (unsigned int sd : seeds) {
                covered[sd] = 1;
            }
            const size_t prevBest = best;
            for (SeedResult &rr : round) {
                cover(rr);
                results.push_back(std::move(rr));
                const size_t k = results.size() - 1;
                if (!results[k].tooSmall && results[k].score > results[best].score) {
                    best = k;
                }
            }
            if (best == prevBest) {
                break;
            }
        }
    }

    void assign(bool single = false) {
        prepare();
        const size_t n = searchResult.alnVec.size();
        std::vector<int> bestOfQ(numQ, -1), bestOfT(numT, -1);
        for (size_t i = 0; i < n; i++) {
            const float tm = searchResult.alnVec[i].tmScore;
            int &bq = bestOfQ[qIdx[i]];
            if (bq < 0 || tm > searchResult.alnVec[bq].tmScore) {
                bq = (int) i;
            }
            int &bt = bestOfT[tIdx[i]];
            if (bt < 0 || tm > searchResult.alnVec[bt].tmScore) {
                bt = (int) i;
            }
        }
        std::vector<unsigned int> seeds;
        for (int b : bestOfQ) {
            if (b >= 0) {
                seeds.push_back((unsigned int) b);
            }
        }
        for (int b : bestOfT) {
            if (b >= 0) {
                seeds.push_back((unsigned int) b);
            }
        }
        std::sort(seeds.begin(), seeds.end());
        seeds.erase(std::unique(seeds.begin(), seeds.end()), seeds.end());
        std::vector<SeedResult> results;
        runSeeds(seeds, results);
        std::vector<unsigned char> covered(n, 0);
        auto cover = [&](SeedResult &r) {
            for (unsigned int i : r.mapping) {
                covered[i] = 1;
            }
        };
        for (unsigned int sd : seeds) {
            covered[sd] = 1;
        }
        for (SeedResult &r : results) {
            cover(r);
        }
        if (chainTmThr > 0.0f) {
            seedBadChains(results, covered, cover);
        } else {
            seedUntried(results, covered, cover);
        }
        for (SeedResult &r : results) {
            if (r.tooSmall) {
                r.mapping.clear();
            }
        }
        std::vector<size_t> order;
        for (size_t k = 0; k < results.size(); k++) {
            if (!results[k].mapping.empty()) {
                order.push_back(k);
            }
        }
        if (order.empty()) {
            return;
        }
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return results[a].score > results[b].score; });
        std::vector<size_t> kept;
        std::vector<unsigned char> qMark(numQ, 0), tMark(numT, 0);
        for (size_t k : order) {
            bool ok = true;
            for (size_t j : kept) {
                if (!disjoint(results[j].mapping, results[k].mapping, qMark, tMark)) {
                    ok = false;
                    break;
                }
            }
            if (ok) {
                kept.push_back(k);
                finalClusters.insert(results[k].mapping);
            }
            if (single) {
                break;
            }
        }
        if (candidates != NULL) {
            std::set<cluster_t> seen;
            for (size_t k : order) {
                if (!seen.insert(results[k].mapping).second) {
                    continue;
                }
                AssignmentCandidate c;
                c.mapping = results[k].mapping;
                c.tr = refineLikeTmAlign(results[k].mapping, results[k].tr);
                c.hasTransform = true;
                candidates->push_back(c);
                if (single) {
                    break;
                }
            }
        }
    }
};

class ComplexScorer {
public:
    ComplexScorer(IndexReader *q3diDbr, IndexReader *t3diDbr, DBReader<unsigned int> &alnDbr, DBReader<unsigned int> *qCaDbr, DBReader<unsigned int> *tCaDbr, unsigned int thread_idx, float minAssignedChainsRatio, int monomerIncludeMode, int nestedThreads, int minAlignedChains)
        : q3diDbr(q3diDbr), t3diDbr(t3diDbr), alnDbr(alnDbr), qCaDbr(qCaDbr), tCaDbr(tCaDbr), thread_idx(thread_idx), minAssignedChainsRatio(minAssignedChainsRatio), monomerIncludeMode(monomerIncludeMode), nestedThreads(std::max(1, nestedThreads)), minAlignedChains(minAlignedChains)  {
        maxChainLen = std::max(q3diDbr->sequenceReader->getMaxSeqLen()+1, t3diDbr->sequenceReader->getMaxSeqLen()+1);
        maxResLen = maxChainLen * 2;
        tmAligner = new TMaligner(maxResLen, false, true, false);
    }
    ~ComplexScorer() {
        delete tmAligner;
        for (size_t i = 0; i < workerAligners.size(); i++) {
            delete workerAligners[i];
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
        searchResult.dropInvalid(monomerIncludeMode);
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
        searchResult.dropInvalid(monomerIncludeMode);
    }

    void reserveAligner(const SearchResult &searchResult) {
        if (maxResLen < maxChainLen * std::min(searchResult.qChainKeys.size(),  searchResult.dbChainKeys.size())) {
            delete tmAligner;
            maxResLen = std::max(searchResult.qChainKeys.size(), searchResult.dbChainKeys.size()) * maxChainLen;
            tmAligner = new TMaligner(maxResLen, false, true, false);
        }
    }

    void getCandidates(SearchResult &searchResult, std::vector<AssignmentCandidate> &candidates, float chainTmThr, int covMode) {
        candidates.clear();
        reserveAligner(searchResult);
        finalClusters.clear();
        ChainAssigner chainAssigner(searchResult, finalClusters, minAssignedChainsRatio, nestedThreads, minAlignedChains, &candidates);
        chainAssigner.setChainTmSeeding(chainTmThr, covMode);
        if (!chainAssigner.getAlnClusters()) {
            candidates.clear();
        }
        finalClusters.clear();
    }

    static void buildAssignment(SearchResult &searchResult, const cluster_t &mapping, Assignment &assignment) {
        assignment = Assignment(searchResult.qResidueLen, searchResult.dbResidueLen);
        for (auto alnIdx : mapping) {
            assignment.appendChainToChainAln(searchResult.alnVec[alnIdx]);
        }
    }

    bool scoreAssignment(Assignment &assignment) {
        if (!assignment.getTmScore(*tmAligner)) {
            return false;
        }
        assignment.updateResultToWriteLines();
        return true;
    }

    void getAssignments(SearchResult &searchResult, std::vector<Assignment> &assignments, bool keepCoordinates) {
        reserveAligner(searchResult);
        finalClusters.clear();
        ChainAssigner chainAssigner(searchResult, finalClusters, minAssignedChainsRatio, nestedThreads, minAlignedChains);
        if (!chainAssigner.getAlnClusters()) {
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
    const int minAlignedChains;
    std::vector<TMaligner *> workerAligners;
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
    bool filterAssignment(
        unsigned int assignmentId,
        Assignment &assignment,
        std::map<unsigned int, std::vector<Assignment>> &tCompBestAssignment,
        chainKeyToComplexId_t &dbChainKeyToComplexIdMap,
        complexIdToChainKeys_t &dbComplexIdToChainKeysMap,
        bool trial = false,
        float *adjustAlnLenOut = NULL
    ) 
    {
        if (!interfaceReady_) {
            computeInterfaceRegion();
            interfaceReady_ = true;
        }
        unsigned int tComplexId = 0;
        unsigned int qalnlen = 0;
        unsigned int talnlen = 0;
        float adjustAlnLen = 0;
        assignment.assignmentId = assignmentId;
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
        if (trial) {
        } else if (par_.covMode == Parameters::COV_MODE_BIDIRECTIONAL && (assignment.qTmScore < par_.filtMultTmThr || assignment.dbTmScore < par_.filtMultTmThr)) {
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
        if (par_.filtChainTmThr > 0 && par_.covMode == Parameters::COV_MODE_BIDIRECTIONAL && (dbChainNum != qChainKeys_.size() || dbChainNum != alnChainNum)) {
            return false;
        }
        computeChainTms(assignment, uString, tString, qChainLengths, dbChainLengths, qTMscores, dbTMscores);
        if (par_.filtChainTmThr > 0) {
            // check chain-tm-threshold 
            // if cov-mode 0, every chain should be aligned, every tm scores should be higher than the threshold
            int chainpassNum = 0;
            if (par_.covMode == Parameters::COV_MODE_BIDIRECTIONAL) {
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
        if (adjustAlnLenOut != NULL) {
            *adjustAlnLenOut = adjustAlnLen;
        }
        if (trial) {
            return true;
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

        assignment.releaseCoordinates();
        tCompBestAssignment[tComplexId].push_back(assignment);
        return true;
    }

    void computeChainTms(Assignment &assignment, const std::string &uString, const std::string &tString,
                         const std::vector<int> &qChainLengths, const std::vector<int> &dbChainLengths,
                         std::vector<float> &qTMscores, std::vector<float> &dbTMscores) const {
        const size_t alnChainNum = assignment.chainToChainResults.size();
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
    }

    float chainTmThreshold() const {
        return par_.filtChainTmThr;
    }

    int covMode() const {
        return par_.covMode;
    }

private:
    const std::vector<unsigned int> &qChainKeys_;
    IndexReader *qDbr_;
    DBReader<unsigned int> *qStructDbr_;
    LocalParameters &par_;

    std::vector<std::vector<unsigned int>> qInterfaceVec_;
    std::map<unsigned int, unsigned int> qChainKeyTochainIdx_;
    bool interfaceReady_ = false;
    unsigned int thread_idx;
};


static void filterComplexPair(
    ComplexScorer &complexScorer,
    ComplexFilter &filter,
    SearchResult &searchResult,
    std::vector<AssignmentCandidate> &candidates,
    std::map<unsigned int, std::vector<Assignment>> &tCompBestAssignment,
    chainKeyToComplexId_t &dbChainKeyToComplexIdMap,
    complexIdToChainKeys_t &dbComplexIdToChainKeysMap,
    unsigned int &assignmentId
) {
    complexScorer.getCandidates(searchResult, candidates, filter.chainTmThreshold(), filter.covMode());
    if (candidates.empty()) {
        return;
    }
    std::map<unsigned int, std::vector<Assignment>> unused;
    std::vector<std::pair<float, size_t>> expected;
    Assignment assignment;
    auto setTransform = [](Assignment &asg, const RigidTransform &tr) {
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                asg.tmResult.u[i][j] = tr.R[3 * i + j];
            }
            asg.tmResult.t[i] = tr.T[i];
        }
        asg.qTmScore = 0.0;
        asg.dbTmScore = 0.0;
        asg.updateResultToWriteLines();
    };
    for (size_t c = 0; c < candidates.size(); c++) {
        if (!candidates[c].hasTransform) {
            expected.emplace_back(std::numeric_limits<float>::max(), c);
            continue;
        }
        ComplexScorer::buildAssignment(searchResult, candidates[c].mapping, assignment);
        setTransform(assignment, candidates[c].tr);
        float adjustAlnLen = 0.0f;
        if (filter.filterAssignment(assignmentId, assignment, unused, dbChainKeyToComplexIdMap, dbComplexIdToChainKeysMap, true, &adjustAlnLen)) {
            expected.emplace_back(adjustAlnLen, c);
        }
    }
    auto chainsOf = [&searchResult](const cluster_t &mapping, std::vector<unsigned int> &q, std::vector<unsigned int> &t) {
        q.clear();
        t.clear();
        for (unsigned int i : mapping) {
            q.push_back(searchResult.alnVec[i].qChain.chainKey);
            t.push_back(searchResult.alnVec[i].dbChain.chainKey);
        }
        std::sort(q.begin(), q.end());
        std::sort(t.begin(), t.end());
    };
    auto shares = [](const std::vector<unsigned int> &a, const std::vector<unsigned int> &b) {
        size_t i = 0, j = 0;
        while (i < a.size() && j < b.size()) {
            if (a[i] == b[j]) return true;
            if (a[i] < b[j]) i++; else j++;
        }
        return false;
    };
    std::vector<std::vector<unsigned int>> keptQ, keptT;
    auto scoreAndFilter = [&](const cluster_t &mapping) -> bool {
        ComplexScorer::buildAssignment(searchResult, mapping, assignment);
        if (!complexScorer.scoreAssignment(assignment)) {
            return false;
        }
        if (!filter.filterAssignment(assignmentId++, assignment, tCompBestAssignment, dbChainKeyToComplexIdMap, dbComplexIdToChainKeysMap)) {
            return false;
        }
        std::vector<unsigned int> q, t;
        chainsOf(mapping, q, t);
        keptQ.push_back(q);
        keptT.push_back(t);
        return true;
    };
    std::vector<unsigned int> q, t;
    bool bestTried = false;
    for (const auto &e : expected) {
        chainsOf(candidates[e.second].mapping, q, t);
        bool different = true;
        for (size_t k = 0; k < keptQ.size() && different; k++) {
            different = !shares(q, keptQ[k]) || !shares(t, keptT[k]);
        }
        if (!different) {
            continue;
        }
        bestTried |= (e.second == 0);
        scoreAndFilter(candidates[e.second].mapping);
    }
    if (keptQ.empty() && !bestTried && !candidates[0].mapping.empty()) {
        scoreAndFilter(candidates[0].mapping);
    }
}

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
        std::map<unsigned int, std::vector<Assignment>> tCompBestAssignment;
        ComplexScorer complexScorer(q3DiDbr, t3DiDbr, alnDbr, qCaDbr, tCaDbr, thread_idx, minAssignedChainsRatio, monomerIncludeMode, par.threads, par.minAlignedChains);
        std::vector<AssignmentCandidate> candidates;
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
                progress.updateProgress();
                continue;
            }
            ComplexFilter filter(qChainKeys, q3DiDbr, qCaDbr, par, thread_idx);
            unsigned int filterAssignmentId = 0;
            for (size_t dbIdx = 0; dbIdx < dbComplexIds.size(); dbIdx++) {
                unsigned int dbComplexId = dbComplexIds[dbIdx];
                std::vector<unsigned int> &dbChainKeys = dbComplexIdToChainKeysMap.at(dbComplexId);
                complexScorer.getSearchResultByDbComplex(qComplexId, dbComplexId, qChainKeys, dbChainKeys, alignmentLinesMap, searchResult);
                if (searchResult.alnVec.empty()) {
                    continue;
                }
                if (useFilter) {
                    filterComplexPair(complexScorer, filter, searchResult, candidates, tCompBestAssignment, dbChainKeyToComplexIdMap, dbComplexIdToChainKeysMap, filterAssignmentId);
                } else {
                    complexScorer.getAssignments(searchResult, assignments, false);
                }
                searchResult.clear();
            }
            SORT_SERIAL(assignments.begin(), assignments.end(), compareAssignment);
            // Filter when multimercluster OR filtering paramters are set by user.
            if (useFilter) {
                for (size_t qChainKeyIdx = 0; qChainKeyIdx < qChainKeys.size(); qChainKeyIdx++) {
                    resultToWrite.clear();
                    unsigned int & qKey = qChainKeys[qChainKeyIdx];
                    for(const auto &pair : tCompBestAssignment) {
                        for (const Assignment &assignment : pair.second) {
                            currentResultToWrite.clear();
                            assignment.getChainToChainResult(qKey, currentResultToWrite);
                            if (currentResultToWrite.empty()) {
                                continue;
                            }
                            getResult(resultToWrite, currentResultToWrite, assignment);
                        }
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
