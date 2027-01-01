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
#include "tmalign/TMalign.h"
#include "FileUtil.h"
#include "LDDT.h"
#include <map>
#include <algorithm>
#include <array>
#include <mutex>
#include <numeric>
#include <atomic>
#include <memory>
#include <climits>
#include <cstdint>
#include <unordered_map>

#ifdef OPENMP
#include <omp.h>
#endif
#define INTERFACE_THRESHOLD 8

// d0 and distance cutoff of a chain TM-score, the same as TMaligner uses for the complex TM-score:
// both come from the shorter length and residue pairs beyond the cutoff do not count
struct ChainTmScale {
    float d02;
    float maxDistSq;
    ChainTmScale(int qLen, int dbLen) {
        float d0Min, normLen, scoreD8, d0, d0Search, dcu0;
        parameter_set4search(qLen, dbLen, d0Min, normLen, scoreD8, d0, d0Search, dcu0);
        d02 = d0 * d0;
        maxDistSq = scoreD8 * scoreD8;
    }
    float term(float distSq) const {
        return (distSq < maxDistSq) ? 1.0f / (1.0f + distSq / d02) : 0.0f;
    }
};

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

    void dropInvalid(int MonomerIncludeMode) {
        if (dbResidueLen == 0)
            alnVec.clear();

        if (MonomerIncludeMode == SKIP_MONOMERS && dbChainKeys.size() < MULTIPLE_CHAINED_COMPLEX)
            alnVec.clear();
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

// Calls f(qx, qy, qz, dbx, dby, dbz) for every matched residue pair of aln, in backtrace order.
template <typename F>
static inline void forEachMatch(const SearchResult &searchResult, const ChainToChainAln &aln, F &&f) {
    const CaPool &q = searchResult.qCa[aln.qPool];
    const CaPool &t = searchResult.dbCa[aln.dbPool];
    const float *qx = q.xyz.data(), *qy = qx + q.len, *qz = qx + 2 * (size_t) q.len;
    const float *tx = t.xyz.data(), *ty = tx + t.len, *tz = tx + 2 * (size_t) t.len;
    const unsigned int *runs = searchResult.matchRuns[aln.runPool].data() + aln.runStart;
    for (unsigned int k = 0; k < aln.runCount; k += 3) {
        const unsigned int qs = runs[k], ts = runs[k + 1], n = runs[k + 2];
        for (unsigned int r = 0; r < n; r++) {
            f(qx[qs + r], qy[qs + r], qz[qs + r], tx[ts + r], ty[ts + r], tz[ts + r]);
        }
    }
}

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

    void reserveCoordinates(size_t matchNum) {
        qCaXVec.reserve(matchNum);
        qCaYVec.reserve(matchNum);
        qCaZVec.reserve(matchNum);
        dbCaXVec.reserve(matchNum);
        dbCaYVec.reserve(matchNum);
        dbCaZVec.reserve(matchNum);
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

// by chains, alignments of the same chains stay in the order of the alignment database
bool compareChainToChainAln(const ChainToChainAln &first, const ChainToChainAln &second) {
    if (first.qChainKey != second.qChainKey) {
        return first.qChainKey < second.qChainKey;
    }
    if (first.dbChainKey != second.dbChainKey) {
        return first.dbChainKey < second.dbChainKey;
    }
    return first.line < second.line;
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

// the transform that applies second after first
static RigidTransform compose(const RigidTransform &second, const RigidTransform &first) {
    RigidTransform out;
    for (int i = 0; i < 3; i++) {
        const double r0 = second.R[3 * i], r1 = second.R[3 * i + 1], r2 = second.R[3 * i + 2];
        for (int j = 0; j < 3; j++) {
            out.R[3 * i + j] = (float) (r0 * first.R[j] + r1 * first.R[3 + j] + r2 * first.R[6 + j]);
        }
        out.T[i] = (float) (r0 * first.T[0] + r1 * first.T[1] + r2 * first.T[2] + second.T[i]);
    }
    return out;
}

static RigidTransform inverse(const RigidTransform &tr) {
    RigidTransform out;
    for (int i = 0; i < 3; i++) {
        double t = 0.0;
        for (int j = 0; j < 3; j++) {
            out.R[3 * i + j] = tr.R[3 * j + i];
            t += (double) tr.R[3 * j + i] * tr.T[j];
        }
        out.T[i] = (float) -t;
    }
    return out;
}

// Complex pairs with at least this many chain-to-chain alignments reuse the results of chain copies
const size_t MIN_ALNS_FOR_COPIES = 1u << 20;

// The chains of a huge complex are mostly copies of a few chains, placed by the symmetry of the
// assembly. Finds the copies, and the symmetry operators that map the whole complex onto itself.
class ChainCopies {
public:
    struct Operator {
        RigidTransform tr;
        // the chain that each chain is mapped onto
        std::vector<unsigned int> image;
    };
    // first chain with the same coordinates up to a rigid transform, and the transform from it
    std::vector<unsigned int> shape;
    std::vector<RigidTransform> fromShape;
    // the operators include the identity
    std::vector<Operator> operators;
    // first chain that an operator maps onto the chain
    std::vector<unsigned int> orbit;

    void clear() {
        shape.clear();
        fromShape.clear();
        operators.clear();
        orbit.clear();
    }

    void find(const std::vector<CaPool> &chains) {
        clear();
        findShapes(chains);
        findOperators(chains);
    }

private:
    // largest distance of the residues of two superposed copies, coordinates are rounded to 0.001
    static constexpr float MAX_COPY_DIST = 0.02f;
    // largest distance between a chain moved by a symmetry operator and the chain it is mapped onto
    static constexpr float MAX_SYMMETRY_DIST = 0.5f;

    static float dist(const CaPool &c, size_t i, size_t j) {
        const float *x = c.xyz.data(), *y = x + c.len, *z = y + c.len;
        return std::sqrt(BasicFunction::dist(x[i], y[i], z[i], x[j], y[j], z[j]));
    }

    static bool isCopy(const CaPool &a, const CaPool &b, RigidTransform &tr) {
        const size_t len = a.len;
        const size_t probes[4] = {0, len / 3, 2 * len / 3, len - 1};
        for (int i = 0; i < 4; i++) {
            for (int j = i + 1; j < 4; j++) {
                if (std::fabs(dist(a, probes[i], probes[j]) - dist(b, probes[i], probes[j])) > 2 * MAX_COPY_DIST) {
                    return false;
                }
            }
        }
        const float *ax = a.xyz.data(), *ay = ax + len, *az = ay + len;
        const float *bx = b.xyz.data(), *by = bx + len, *bz = by + len;
        SuperpositionFit fit;
        for (size_t i = 0; i < len; i++) {
            fit.add(ax[i], ay[i], az[i], bx[i], by[i], bz[i]);
        }
        if (!fit.solve(tr)) {
            return false;
        }
        for (size_t i = 0; i < len; i++) {
            float x, y, z;
            tr.apply(ax[i], ay[i], az[i], x, y, z);
            if (!(BasicFunction::dist(x, y, z, bx[i], by[i], bz[i]) < MAX_COPY_DIST * MAX_COPY_DIST)) {
                return false;
            }
        }
        return true;
    }

    void findShapes(const std::vector<CaPool> &chains) {
        const RigidTransform identity = {{1, 0, 0, 0, 1, 0, 0, 0, 1}, {0, 0, 0}};
        shape.resize(chains.size());
        fromShape.assign(chains.size(), identity);
        std::unordered_map<unsigned int, std::vector<unsigned int>> shapesByLen;
        for (size_t c = 0; c < chains.size(); c++) {
            shape[c] = (unsigned int) c;
            if (chains[c].len < 3) {
                continue;
            }
            std::vector<unsigned int> &shapes = shapesByLen[chains[c].len];
            for (size_t i = 0; i < shapes.size() && shape[c] == c; i++) {
                RigidTransform tr;
                if (isCopy(chains[shapes[i]], chains[c], tr)) {
                    shape[c] = shapes[i];
                    fromShape[c] = tr;
                }
            }
            if (shape[c] == c) {
                shapes.push_back((unsigned int) c);
            }
        }
    }

    void findOperators(const std::vector<CaPool> &chains) {
        const size_t n = chains.size();
        // centroid, first and last residue of every chain
        struct Position {
            float p[3][3];
        };
        std::vector<Position> pos(n);
        std::vector<std::pair<float, unsigned int>> byX;
        std::vector<unsigned int> copies(n, 0);
        for (size_t c = 0; c < n; c++) {
            const size_t len = chains[c].len;
            if (len == 0) {
                continue;
            }
            for (int d = 0; d < 3; d++) {
                const float *v = chains[c].xyz.data() + d * len;
                double sum = 0.0;
                for (size_t i = 0; i < len; i++) {
                    sum += v[i];
                }
                pos[c].p[0][d] = (float) (sum / len);
                pos[c].p[1][d] = v[0];
                pos[c].p[2][d] = v[len - 1];
            }
            byX.emplace_back(pos[c].p[0][0], (unsigned int) c);
            copies[shape[c]]++;
        }
        std::sort(byX.begin(), byX.end());
        // an operator maps every chain onto a copy, so the copies of any chain give all operators.
        // Among the chains with the fewest copies, the longest one has the most accurate transforms.
        size_t probe = n;
        for (size_t c = 0; c < n; c++) {
            if (copies[c] > 0 && chains[c].len >= 3 && (probe == n || copies[c] < copies[probe]
                || (copies[c] == copies[probe] && chains[c].len > chains[probe].len))) {
                probe = c;
            }
        }
        orbit.resize(n);
        for (size_t c = 0; c < n; c++) {
            orbit[c] = (unsigned int) c;
        }
        for (size_t k = 0; k < n && probe < n; k++) {
            if (shape[k] != probe) {
                continue;
            }
            Operator op;
            op.tr = fromShape[k];
            op.image.assign(n, UINT_MAX);
            std::vector<unsigned char> used(n, 0);
            bool valid = true;
            for (size_t c = 0; c < n && valid; c++) {
                if (chains[c].len == 0) {
                    op.image[c] = (unsigned int) c;
                    continue;
                }
                float moved[3][3];
                for (int i = 0; i < 3; i++) {
                    op.tr.apply(pos[c].p[i][0], pos[c].p[i][1], pos[c].p[i][2], moved[i][0], moved[i][1], moved[i][2]);
                }
                std::vector<std::pair<float, unsigned int>>::const_iterator it =
                    std::lower_bound(byX.begin(), byX.end(), std::make_pair(moved[0][0] - MAX_SYMMETRY_DIST, 0u));
                for (; it != byX.end() && it->first <= moved[0][0] + MAX_SYMMETRY_DIST && op.image[c] == UINT_MAX; ++it) {
                    const unsigned int o = it->second;
                    bool same = shape[o] == shape[c] && used[o] == 0;
                    for (int i = 0; i < 3 && same; i++) {
                        same = BasicFunction::dist(moved[i][0], moved[i][1], moved[i][2], pos[o].p[i][0], pos[o].p[i][1], pos[o].p[i][2])
                               < MAX_SYMMETRY_DIST * MAX_SYMMETRY_DIST;
                    }
                    if (same) {
                        op.image[c] = o;
                        used[o] = 1;
                    }
                }
                valid = op.image[c] != UINT_MAX;
            }
            if (valid) {
                for (size_t c = 0; c < n; c++) {
                    orbit[op.image[c]] = std::min(orbit[op.image[c]], (unsigned int) c);
                }
                operators.push_back(op);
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

struct AssignmentCandidate {
    cluster_t mapping;
    RigidTransform tr;
    bool hasTransform = false;
    // sorted symmetry classes of the mapped alignments, empty for complexes without symmetry
    cluster_t classes;
};

// minimum number of seeds times alignments to refine the seeds in parallel
const size_t MIN_SEED_WORK_FOR_THREADS = 1024;
// mappings of symmetric complexes that share at least this part of their classes are variants
const double MIN_VARIANT_SHARE = 0.9;

// Maps the chains of two complexes onto each other. Every seed is the superposition of one chain-to-chain
// alignment. Chains are mapped greedily by their TM-score contribution under it, then the superposition is
// refit to the mapped chains, until the complex TM-score does not increase anymore.
class ChainAssigner {
public:
    ChainAssigner(const SearchResult &searchResult, float minCov, int threads, int minAlignedChains)
        : searchResult(searchResult), threads(std::max(1, threads)), minAlignedChains(std::max(0, minAlignedChains)) {
        minimumClusterSize = std::ceil((float) searchResult.qChainKeys.size() * minCov);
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

    void setCopies(const ChainCopies &q, const ChainCopies &t) {
        qCopies = &q;
        dbCopies = &t;
    }

    // the different mappings by descending TM-score
    std::vector<AssignmentCandidate> getMappings() {
        std::vector<AssignmentCandidate> mappings;
        const size_t alnNum = searchResult.alnVec.size();
        indexChains();
        // if Query or Target is a Monomer Complex.
        if (std::min(searchResult.qChainKeys.size(), searchResult.dbChainKeys.size()) < MULTIPLE_CHAINED_COMPLEX) {
            if (minimumClusterSize < MULTIPLE_CHAINED_COMPLEX && alnNum > 0) {
                findMappings(mappings, true);
            }
            return mappings;
        }
        // not enough chains are aligned
        if (std::min(numQ, numT) < minimumClusterSize) {
            return mappings;
        }
        if (numQ == alnNum && numT == alnNum) {
            // no chain has two alignments, so they are one mapping
            mappings.emplace_back();
            for (unsigned int i = 0; i < alnNum; i++) {
                mappings.back().mapping.push_back(i);
            }
            return mappings;
        }
        findMappings(mappings, false);
        return mappings;
    }

    // moves the transforms closer to the ones that TMaligner will find
    void refineTransforms(std::vector<AssignmentCandidate> &mappings) const {
        const int extra = searchResult.alnVec.size() >= MIN_SEED_WORK_FOR_THREADS ? claimSpareThreads(std::min(threads, (int) mappings.size()) - 1) : 0;
#pragma omp parallel for schedule(dynamic, 1) num_threads(1 + extra) if (extra > 0)
        for (size_t c = 0; c < mappings.size(); c++) {
            if (mappings[c].hasTransform) {
                mappings[c].tr = refineLikeTmAlign(mappings[c].mapping, mappings[c].tr);
            }
        }
        releaseSpareThreads(extra);
    }

    // the mappings to report without the filter: every mapping that pairs the chains differently than the better ones
    std::set<cluster_t> selectDifferent(const std::vector<AssignmentCandidate> &mappings) const {
        std::set<cluster_t> selected;
        std::vector<unsigned char> pairUsed(searchResult.alnVec.size(), 0);
        std::vector<unsigned char> qMark(numQ, 0), tMark(numT, 0);
        for (const AssignmentCandidate &candidate : mappings) {
            const cluster_t &mapping = candidate.mapping;
            // every rotation of a huge symmetric complex would be another mapping, only report the ones that use other chains
            const bool different = hasSymmetry()
                ? std::all_of(selected.begin(), selected.end(), [&](const cluster_t &s) { return disjoint(s, mapping, qMark, tMark); })
                : std::none_of(mapping.begin(), mapping.end(), [&](unsigned int i) { return pairUsed[i]; });
            if (different) {
                selected.insert(mapping);
                for (unsigned int i : mapping) {
                    pairUsed[i] = 1;
                }
            }
        }
        return selected;
    }

private:

    const SearchResult &searchResult;
    const int threads;
    const unsigned int minAlignedChains;
    float chainTmThr = 0.0f;
    int chainTmCovMode = 0;
    unsigned int minimumClusterSize;
    double invD02;
    double scoreD8Sq;
    double searchCutSq;
    size_t numQ = 0, numT = 0;
    const ChainCopies *qCopies = NULL;
    const ChainCopies *dbCopies = NULL;
    // Alignments that symmetry operators of the two complexes map onto each other are in the same class.
    // Seeds of the same class end in equivalent mappings. Without symmetry, every alignment is a class.
    std::vector<unsigned int> classOf;
    size_t classNum = 0;

    // margin in Angstrom of the centroid distance bounds against rounding
    static constexpr float BOUND_SLACK = 0.01f;
    // centroids of the matched residues: x, y, z of the query and x, y, z of the target
    std::vector<float> centroids[6];
    // largest difference between the distance of two matched residues and the distance of the centroids
    std::vector<float> radius;
    // alignments with a larger squared centroid distance do not contribute to the TM-score
    std::vector<float> reachSq;
    std::vector<unsigned int> qIdx, tIdx;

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
            qKeys[i] = searchResult.alnVec[i].qChainKey;
            tKeys[i] = searchResult.alnVec[i].dbChainKey;
        }
        numQ = denseIndex(qKeys, qIdx);
        numT = denseIndex(tKeys, tIdx);
    }

    void prepare() {
        const size_t n = searchResult.alnVec.size();
        for (int d = 0; d < 6; d++) {
            centroids[d].resize(n);
        }
        radius.resize(n);
        reachSq.resize(n);
        const float scoreD8 = std::sqrt(scoreD8Sq);
        const int extra = n >= MIN_ALNS_FOR_COPIES ? claimSpareThreads(threads - 1) : 0;
#pragma omp parallel for schedule(static) num_threads(1 + extra) if (extra > 0)
        for (size_t i = 0; i < n; i++) {
            const ChainToChainAln &aln = searchResult.alnVec[i];
            const size_t m = aln.matches;
            double s[6] = {0, 0, 0, 0, 0, 0};
            forEachMatch(searchResult, aln, [&](float qx, float qy, float qz, float tx, float ty, float tz) {
                s[0] += qx; s[1] += qy; s[2] += qz;
                s[3] += tx; s[4] += ty; s[5] += tz;
            });
            const double inv = (m > 0) ? 1.0 / m : 0.0;
            float cen[6];
            for (int d = 0; d < 6; d++) {
                cen[d] = (float) (s[d] * inv);
                centroids[d][i] = cen[d];
            }
            float rq = 0.0f, rt = 0.0f;
            forEachMatch(searchResult, aln, [&](float ax, float ay, float az, float bx, float by, float bz) {
                const float qx = ax - cen[0], qy = ay - cen[1], qz = az - cen[2];
                const float tx = bx - cen[3], ty = by - cen[4], tz = bz - cen[5];
                rq = std::max(rq, qx * qx + qy * qy + qz * qz);
                rt = std::max(rt, tx * tx + ty * ty + tz * tz);
            });
            radius[i] = std::sqrt(rq) + std::sqrt(rt) + BOUND_SLACK;
            reachSq[i] = (radius[i] + scoreD8 + BOUND_SLACK) * (radius[i] + scoreD8 + BOUND_SLACK);
        }
        releaseSpareThreads(extra);
        findClasses();
    }

    bool hasSymmetry() const {
        return qCopies != NULL && dbCopies != NULL && (qCopies->operators.size() > 1 || dbCopies->operators.size() > 1);
    }

    void findClasses() {
        const size_t n = searchResult.alnVec.size();
        classNum = n;
        classOf.clear();
        if (!hasSymmetry()) {
            return;
        }
        typedef std::pair<uint64_t, uint64_t> ClassKey;
        struct ClassKeyHash {
            size_t operator()(const ClassKey &k) const {
                return (k.first * 0x9E3779B97F4A7C15ULL) ^ ((k.second + 0x632BE59BD9B4E019ULL) * 0xD6E8FEB86659FD93ULL);
            }
        };
        std::unordered_map<ClassKey, unsigned int, ClassKeyHash> classes;
        classOf.resize(n);
        for (size_t i = 0; i < n; i++) {
            const ChainToChainAln &aln = searchResult.alnVec[i];
            // copies with the same matches share their runs
            const ClassKey key(((uint64_t) qCopies->orbit[aln.qPool] << 32) | dbCopies->orbit[aln.dbPool],
                               ((uint64_t) aln.runPool << 48) | aln.runStart);
            classOf[i] = classes.emplace(key, (unsigned int) classes.size()).first->second;
        }
        classNum = classes.size();
    }

    size_t getClass(size_t i) const {
        return classOf.empty() ? i : classOf[i];
    }

    // sorted classes of the alignments, the same for equivalent mappings
    cluster_t getClasses(const cluster_t &mapping) const {
        cluster_t classes;
        classes.reserve(mapping.size());
        for (unsigned int i : mapping) {
            classes.push_back(classOf[i]);
        }
        std::sort(classes.begin(), classes.end());
        return classes;
    }

    // keeps the first seed of every class
    void dropEquivalentSeeds(std::vector<unsigned int> &seeds) const {
        if (classOf.empty()) {
            return;
        }
        std::unordered_set<unsigned int> seen;
        seeds.erase(std::remove_if(seeds.begin(), seeds.end(), [&](unsigned int s) { return !seen.insert(classOf[s]).second; }), seeds.end());
    }

    double term(double d2) const {
        return (d2 < scoreD8Sq) ? 1.0 / (1.0 + d2 * invD02) : 0.0;
    }

    double contribution(size_t i, const RigidTransform &tr) const {
        const ChainToChainAln &aln = searchResult.alnVec[i];
        const CaPool &q = searchResult.qCa[aln.qPool];
        const CaPool &t = searchResult.dbCa[aln.dbPool];
        const unsigned int *runs = searchResult.matchRuns[aln.runPool].data() + aln.runStart;
        const size_t BLOCK = 64;
        double terms[BLOCK];
        double sum = 0.0;
        for (unsigned int k = 0; k < aln.runCount; k += 3) {
            const float *qx = q.xyz.data() + runs[k], *qy = qx + q.len, *qz = qy + q.len;
            const float *tx = t.xyz.data() + runs[k + 1], *ty = tx + t.len, *tz = ty + t.len;
            for (size_t start = 0; start < runs[k + 2]; start += BLOCK) {
                const size_t n = std::min(BLOCK, runs[k + 2] - start);
                for (size_t r = 0; r < n; r++) {
                    float x, y, z;
                    tr.apply(tx[start + r], ty[start + r], tz[start + r], x, y, z);
                    x -= qx[start + r];
                    y -= qy[start + r];
                    z -= qz[start + r];
                    const double d2 = x * x + y * y + z * z;
                    const double value = 1.0 / (1.0 + d2 * invD02);
                    terms[r] = (d2 < scoreD8Sq) ? value : 0.0;
                }
                // summed up in order, so that the sum does not depend on the vectorization
                for (size_t r = 0; r < n; r++) {
                    sum += terms[r];
                }
            }
        }
        return sum;
    }

    // Upper bound of contribution() from the distance of the centroids of the matched residues.
    // The mean of the squared residue distances is at least centroidDist^2, and every distance is
    // within radius of centroidDist. 1 / (1 + d^2 / d0^2) is convex in d^2, so with a given mean its
    // sum is largest if all distances are at the ends of their range.
    double contributionBound(size_t i, float centroidDistSq) const {
        const double dist = std::sqrt(centroidDistSq);
        const double lo = std::max(0.0, dist - radius[i]);
        if (lo * lo >= scoreD8Sq) {
            return 0.0;
        }
        const double hi = dist + radius[i];
        const double loSq = lo * lo, hiSq = hi * hi;
        const double mean = std::max(0.0, dist - BOUND_SLACK) * std::max(0.0, dist - BOUND_SLACK);
        const double loTerm = 1.0 / (1.0 + loSq * invD02);
        const double hiTerm = 1.0 / (1.0 + hiSq * invD02);
        const double farShare = std::min(1.0, std::max(0.0, (mean - loSq) / (hiSq - loSq)));
        return searchResult.alnVec[i].matches * (loTerm - farShare * (loTerm - hiTerm)) * (1.0 + 1e-6);
    }

    // Adds the alignments that may contribute to the TM-score under tr to the heap
    void collectEntries(const RigidTransform &tr, std::vector<Entry> &heap) const {
        const size_t n = searchResult.alnVec.size();
        const float *qx = centroids[0].data(), *qy = centroids[1].data(), *qz = centroids[2].data();
        const float *tx = centroids[3].data(), *ty = centroids[4].data(), *tz = centroids[5].data();
        const float *maxDistSq = reachSq.data();
        const size_t BLOCK = 256;
        float distSq[BLOCK];
        heap.clear();
        for (size_t start = 0; start < n; start += BLOCK) {
            const size_t blockLen = std::min(BLOCK, n - start);
            unsigned int inReach = 0;
            for (size_t b = 0; b < blockLen; b++) {
                const size_t i = start + b;
                float x, y, z;
                tr.apply(tx[i], ty[i], tz[i], x, y, z);
                x -= qx[i];
                y -= qy[i];
                z -= qz[i];
                distSq[b] = x * x + y * y + z * z;
                inReach += distSq[b] < maxDistSq[i];
            }
            if (inReach == 0) {
                continue;
            }
            for (size_t b = 0; b < blockLen; b++) {
                if (distSq[b] < maxDistSq[start + b]) {
                    const double bound = contributionBound(start + b, distSq[b]);
                    if (bound > 0.0) {
                        heap.push_back({bound, (unsigned int) (start + b), false});
                    }
                }
            }
        }
    }

    double mapChains(const RigidTransform &tr, Scratch &sc, cluster_t &picked) const {
        std::vector<Entry> &heap = sc.heap;
        sc.qUsed.assign(numQ, 0);
        sc.tUsed.assign(numT, 0);
        collectEntries(tr, heap);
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
            forEachMatch(searchResult, aln, [&](float qx, float qy, float qz, float tx, float ty, float tz) {
                float x, y, z;
                tr.apply(tx, ty, tz, x, y, z);
                const float dx = x - qx;
                const float dy = y - qy;
                const float dz = z - qz;
                const float w = (float) term(dx * dx + dy * dy + dz * dz);
                fit.add(tx, ty, tz, qx, qy, qz, w * w);
            });
        }
        return fit.solve(out);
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
                forEachMatch(searchResult, aln, [&](float qx, float qy, float qz, float tx, float ty, float tz) {
                    float x, y, z;
                    tr.apply(tx, ty, tz, x, y, z);
                    x -= qx;
                    y -= qy;
                    z -= qz;
                    const double d2 = x * x + y * y + z * z;
                    score += term(d2);
                    const bool close = d2 < searchCutSq;
                    inCut.push_back(close);
                    if (close) {
                        fit.add(tx, ty, tz, qx, qy, qz);
                    }
                });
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
        RigidTransform tr = searchResult.alnVec[s].superposition, next;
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
        // threads do not pay off for a few seeds on a small complex pair
        const bool parallel = seeds.size() * searchResult.alnVec.size() >= MIN_SEED_WORK_FOR_THREADS;
        results.assign(seeds.size(), SeedResult());
        size_t end = 0;
        for (size_t start = 0; start < seeds.size(); start = end) {
            const int extra = parallel ? claimSpareThreads((int) std::min((size_t) threads, seeds.size() - start) - 1) : 0;
            // the seeds of huge complex pairs take long, look for threads that became idle in between
            end = searchResult.alnVec.size() >= MIN_ALNS_FOR_COPIES ? std::min(seeds.size(), start + 4 * (1 + (size_t) extra)) : seeds.size();
#pragma omp parallel num_threads(1 + extra) if (extra > 0)
            {
                Scratch sc;
#pragma omp for schedule(dynamic, 1)
                for (size_t k = start; k < end; k++) {
                    SeedResult &r = results[k];
                    runSeed(seeds[k], sc, r);
                    r.tooSmall = (r.mapping.size() < minSize);
                }
            }
            releaseSpareThreads(extra);
        }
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
        const unsigned int qLen = searchResult.qCa[aln.qPool].len;
        const unsigned int tLen = searchResult.dbCa[aln.dbPool].len;
        const ChainTmScale scale(qLen, tLen);
        double sum = 0.0;
        forEachMatch(searchResult, aln, [&](float qx, float qy, float qz, float tx, float ty, float tz) {
            float x, y, z;
            tr.apply(tx, ty, tz, x, y, z);
            x -= qx;
            y -= qy;
            z -= qz;
            sum += scale.term(x * x + y * y + z * z);
        });
        qTm = (qLen > 0) ? (float) (sum / qLen) : 0.0f;
        tTm = (tLen > 0) ? (float) (sum / tLen) : 0.0f;
    }

    // The alignments with the highest TM-score of the wanted query and target chains. Covered alignments are left out.
    std::vector<unsigned int> bestAlignments(const std::vector<unsigned char> &qWanted, const std::vector<unsigned char> &tWanted,
                                             const std::vector<unsigned char> &covered) const {
        const std::vector<ChainToChainAln> &alns = searchResult.alnVec;
        std::vector<unsigned int> bestOfQ(numQ, UINT_MAX), bestOfT(numT, UINT_MAX);
        auto update = [&alns](unsigned int &best, unsigned int i) {
            if (best == UINT_MAX || alns[i].tmScore > alns[best].tmScore) {
                best = i;
            }
        };
        for (unsigned int i = 0; i < alns.size(); i++) {
            if (covered[getClass(i)]) {
                continue;
            }
            if (qWanted[qIdx[i]]) {
                update(bestOfQ[qIdx[i]], i);
            }
            if (tWanted[tIdx[i]]) {
                update(bestOfT[tIdx[i]], i);
            }
        }
        std::vector<unsigned int> seeds(bestOfQ);
        seeds.insert(seeds.end(), bestOfT.begin(), bestOfT.end());
        std::sort(seeds.begin(), seeds.end());
        seeds.erase(std::unique(seeds.begin(), seeds.end()), seeds.end());
        if (!seeds.empty() && seeds.back() == UINT_MAX) {
            seeds.pop_back();
        }
        dropEquivalentSeeds(seeds);
        return seeds;
    }

    // adds the result of a seed, the alignments in its mapping do not have to be tried as seeds anymore
    void addResult(unsigned int seed, SeedResult &result, std::vector<SeedResult> &results, std::vector<unsigned char> &covered) const {
        covered[getClass(seed)] = 1;
        for (unsigned int i : result.mapping) {
            covered[getClass(i)] = 1;
        }
        results.push_back(std::move(result));
    }

    void addSeeds(const std::vector<unsigned int> &seeds, std::vector<SeedResult> &results, std::vector<unsigned char> &covered) const {
        std::vector<SeedResult> seedResults;
        runSeeds(seeds, seedResults);
        for (size_t k = 0; k < seeds.size(); k++) {
            addResult(seeds[k], seedResults[k], results, covered);
        }
    }

    // tries all alignments that are not in a mapping yet
    void seedUntried(std::vector<SeedResult> &results, std::vector<unsigned char> &covered) const {
        std::vector<unsigned int> rest;
        for (unsigned int i = 0; i < searchResult.alnVec.size(); i++) {
            if (!covered[getClass(i)]) {
                rest.push_back(i);
            }
        }
        std::stable_sort(rest.begin(), rest.end(), [&](unsigned int a, unsigned int b) {
            return searchResult.alnVec[a].tmScore > searchResult.alnVec[b].tmScore;
        });
        std::vector<unsigned int> seeds;
        std::vector<SeedResult> seedResults;
        std::vector<unsigned char> inBatch(classNum, 0);
        size_t pos = 0;
        while (true) {
            seeds.clear();
            for (; pos < rest.size() && seeds.size() < (size_t) threads; pos++) {
                const size_t c = getClass(rest[pos]);
                if (!covered[c] && !inBatch[c]) {
                    seeds.push_back(rest[pos]);
                    inBatch[c] = 1;
                }
            }
            if (seeds.empty()) {
                break;
            }
            runSeeds(seeds, seedResults);
            for (size_t k = 0; k < seeds.size(); k++) {
                // may be in the mapping of an earlier seed of the same batch
                if (!covered[getClass(seeds[k])]) {
                    addResult(seeds[k], seedResults[k], results, covered);
                }
            }
        }
    }

    // tries other alignments of the chains that fail --chain-tm-threshold in the best mapping, while it improves
    void seedBadChains(std::vector<SeedResult> &results, std::vector<unsigned char> &covered) const {
        size_t best = SIZE_MAX, checked = 0;
        while (true) {
            const size_t prevBest = best;
            for (; checked < results.size(); checked++) {
                if (!results[checked].tooSmall && (best == SIZE_MAX || results[checked].score > results[best].score)) {
                    best = checked;
                }
            }
            if (best == prevBest) {
                break;
            }
            std::vector<unsigned char> qBad(numQ, 0), tBad(numT, 0);
            for (unsigned int i : results[best].mapping) {
                float qTm, tTm;
                chainTms(i, results[best].tr, qTm, tTm);
                const bool good = (chainTmCovMode == Parameters::COV_MODE_TARGET) ? (tTm >= chainTmThr)
                                : (chainTmCovMode == Parameters::COV_MODE_QUERY) ? (qTm >= chainTmThr)
                                : (qTm >= chainTmThr && tTm >= chainTmThr);
                if (!good) {
                    qBad[qIdx[i]] = 1;
                    tBad[tIdx[i]] = 1;
                }
            }
            const std::vector<unsigned int> seeds = bestAlignments(qBad, tBad, covered);
            if (seeds.empty()) {
                break;
            }
            addSeeds(seeds, results, covered);
        }
    }

    // index of the alignment between two chains, or the number of alignments if there is none
    size_t findAlignment(unsigned int qChainKey, unsigned int dbChainKey) const {
        const std::vector<ChainToChainAln> &alns = searchResult.alnVec;
        const std::vector<ChainToChainAln>::const_iterator it = std::lower_bound(alns.begin(), alns.end(), std::make_pair(qChainKey, dbChainKey),
            [](const ChainToChainAln &a, const std::pair<unsigned int, unsigned int> &keys) {
                return a.qChainKey != keys.first ? a.qChainKey < keys.first : a.dbChainKey < keys.second;
            });
        const bool found = it != alns.end() && it->qChainKey == qChainKey && it->dbChainKey == dbChainKey;
        return found ? it - alns.begin() : alns.size();
    }

    // Whether two symmetry operators map the chain pairs of a onto the chain pairs of b
    bool isEquivalent(const cluster_t &a, const cluster_t &b) const {
        const std::vector<ChainToChainAln> &alns = searchResult.alnVec;
        std::vector<unsigned int> mate(searchResult.qChainKeys.size(), UINT_MAX);
        for (unsigned int i : b) {
            mate[alns[i].qPool] = alns[i].dbPool;
        }
        for (const ChainCopies::Operator &qOp : qCopies->operators) {
            for (const ChainCopies::Operator &dbOp : dbCopies->operators) {
                size_t m = 0;
                while (m < a.size() && mate[qOp.image[alns[a[m]].qPool]] == dbOp.image[alns[a[m]].dbPool]) {
                    m++;
                }
                if (m == a.size()) {
                    return true;
                }
            }
        }
        return false;
    }

    // Only one seed per class was refined. Drops results that are equivalent to a better one, and adds the
    // equivalent mappings that use other chains of the query or of the target right after their result.
    void addEquivalentMappings(std::vector<SeedResult> &results, std::vector<size_t> &order) const {
        struct UsedChains {
            std::vector<unsigned char> q, t;
        };
        const std::vector<ChainToChainAln> &alns = searchResult.alnVec;
        std::vector<size_t> extended;
        // results by the classes of their alignments, equivalent mappings have the same classes
        std::map<cluster_t, std::vector<size_t>> byClasses;
        for (size_t k : order) {
            const cluster_t mapping = results[k].mapping;
            std::vector<size_t> &sameClasses = byClasses[getClasses(mapping)];
            bool known = false;
            for (size_t i = 0; i < sameClasses.size() && !known; i++) {
                known = isEquivalent(mapping, results[sameClasses[i]].mapping);
            }
            if (known) {
                continue;
            }
            sameClasses.push_back(k);
            extended.push_back(k);
            std::vector<UsedChains> used;
            auto use = [&](const cluster_t &m) {
                used.emplace_back();
                used.back().q.assign(searchResult.qChainKeys.size(), 0);
                used.back().t.assign(searchResult.dbChainKeys.size(), 0);
                for (unsigned int i : m) {
                    used.back().q[alns[i].qPool] = 1;
                    used.back().t[alns[i].dbPool] = 1;
                }
            };
            use(mapping);
            for (const ChainCopies::Operator &qOp : qCopies->operators) {
                for (const ChainCopies::Operator &dbOp : dbCopies->operators) {
                    bool overlap = false;
                    for (size_t u = 0; u < used.size() && !overlap; u++) {
                        bool qShared = false, tShared = false;
                        for (size_t m = 0; m < mapping.size() && !(qShared && tShared); m++) {
                            qShared |= used[u].q[qOp.image[alns[mapping[m]].qPool]] != 0;
                            tShared |= used[u].t[dbOp.image[alns[mapping[m]].dbPool]] != 0;
                        }
                        overlap = qShared && tShared;
                    }
                    if (overlap) {
                        continue;
                    }
                    SeedResult r;
                    for (unsigned int i : mapping) {
                        const size_t idx = findAlignment(searchResult.qChainKeys[qOp.image[alns[i].qPool]], searchResult.dbChainKeys[dbOp.image[alns[i].dbPool]]);
                        if (idx == alns.size()) {
                            break;
                        }
                        r.mapping.push_back((unsigned int) idx);
                    }
                    if (r.mapping.size() != mapping.size()) {
                        continue;
                    }
                    std::sort(r.mapping.begin(), r.mapping.end());
                    r.score = results[k].score;
                    r.tr = compose(qOp.tr, compose(results[k].tr, inverse(dbOp.tr)));
                    use(r.mapping);
                    extended.push_back(results.size());
                    results.push_back(std::move(r));
                }
            }
        }
        order.swap(extended);
    }

    // appends the different mappings by descending TM-score, only the best one if single
    void findMappings(std::vector<AssignmentCandidate> &mappings, bool single) {
        prepare();
        std::vector<SeedResult> results;
        std::vector<unsigned char> covered(classNum, 0);
        addSeeds(bestAlignments(std::vector<unsigned char>(numQ, 1), std::vector<unsigned char>(numT, 1), covered), results, covered);
        if (chainTmThr > 0.0f) {
            seedBadChains(results, covered);
        } else {
            seedUntried(results, covered);
        }
        std::vector<size_t> order;
        for (size_t k = 0; k < results.size(); k++) {
            if (!results[k].tooSmall) {
                order.push_back(k);
            }
        }
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return results[a].score > results[b].score; });
        if (hasSymmetry() && !single) {
            addEquivalentMappings(results, order);
        }
        std::set<cluster_t> seen;
        for (size_t k : order) {
            if (!seen.insert(results[k].mapping).second) {
                continue;
            }
            AssignmentCandidate c;
            c.mapping = std::move(results[k].mapping);
            c.tr = results[k].tr;
            c.hasTransform = true;
            if (!classOf.empty()) {
                c.classes = getClasses(c.mapping);
            }
            mappings.push_back(std::move(c));
            if (single) {
                break;
            }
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

// TMscore8_search_standard searches alignments of at least this length in OpenMP tasks
const unsigned int MIN_MATCHES_FOR_HELPERS = 16384;

class ComplexScorer {
public:
    ComplexScorer(IndexReader *q3diDbr, IndexReader *t3diDbr, DBReader<unsigned int> *qCaDbr, DBReader<unsigned int> *tCaDbr, unsigned int thread_idx, float minAssignedChainsRatio, int monomerIncludeMode, int threads, int minAlignedChains)
        : q3diDbr(q3diDbr), t3diDbr(t3diDbr), qCaDbr(qCaDbr), tCaDbr(tCaDbr), thread_idx(thread_idx), minAssignedChainsRatio(minAssignedChainsRatio), monomerIncludeMode(monomerIncludeMode), threads(threads), minAlignedChains(minAlignedChains) {
        maxChainLen = std::max(q3diDbr->sequenceReader->getMaxSeqLen()+1, t3diDbr->sequenceReader->getMaxSeqLen()+1);
        maxResLen = maxChainLen * 2;
        tmAligner.reset(new TMaligner(maxResLen, false, true, false));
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
        while (aligners.size() < (size_t) (1 + extra)) {
            aligners.emplace_back(new TMaligner(maxChainLen * 2, false, true, false));
        }
        if (searchResult.matchRuns.size() < (size_t) (1 + extra)) {
            searchResult.matchRuns.resize(1 + extra);
        }
        const size_t lineNum = alns.size();
        qCopies.clear();
        dbCopies.clear();
        // the lines to superpose, and for the others the line in firstLines that they are a copy of
        std::vector<size_t> firstLines;
        std::vector<unsigned int> copyOf;
        if (lineNum >= MIN_ALNS_FOR_COPIES) {
            qCopies.find(searchResult.qCa);
            dbCopies.find(searchResult.dbCa);
            findCopiedLines(begin, lineNum, 1 + extra, getDbIdx, firstLines, copyOf);
        } else {
            firstLines.resize(lineNum);
            std::iota(firstLines.begin(), firstLines.end(), 0);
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
            for (size_t n = 0; n < firstLines.size(); n++) {
                const size_t i = firstLines[n];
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
                float *qCa = searchResult.qCa[aln.qPool].xyz.data();
                float *dbCa = searchResult.dbCa[aln.dbPool].xyz.data();
                if (currQIdx != line.qIdx) {
                    aligner.initQuery(qCa, &qCa[res.qLen], &qCa[res.qLen * 2], NULL, res.qLen);
                    currQIdx = line.qIdx;
                }
                const TMaligner::TMscoreResult tmResult = aligner.computeTMscore(dbCa, &dbCa[res.dbLen], &dbCa[res.dbLen * 2], res.dbLen, res.qStartPos, res.dbStartPos, res.backtrace, res.qLen);
                aln.tmScore = (float) tmResult.tmscore;
                std::copy_n(&tmResult.u[0][0], 9, aln.superposition.R);
                std::copy_n(tmResult.t, 3, aln.superposition.T);
                aln.runPool = workerIdx;
                aln.runStart = runs.size();
                aln.matches = appendMatchRuns(res, runs);
                aln.runCount = (unsigned int) (runs.size() - aln.runStart);
            }
#pragma omp for schedule(static)
            for (size_t i = 0; i < copyOf.size(); i++) {
                const size_t first = firstLines[copyOf[i]];
                if (first != i && alns[first].matches > 0) {
                    alns[i] = copyAlignment(alns[first], begin[i], qChainKeys[begin[i].qIdx], getDbIdx(begin[i].dbChainKey));
                }
            }
        }
        releaseSpareThreads(extra);

        alns.erase(std::remove_if(alns.begin(), alns.end(), [](const ChainToChainAln &aln) { return aln.matches == 0; }), alns.end());
        // only the first alignment between two chains is used
        SORT_SERIAL(alns.begin(), alns.end(), compareChainToChainAln);
        alns.erase(std::unique(alns.begin(), alns.end(), [](const ChainToChainAln &a, const ChainToChainAln &b) {
            return a.qChainKey == b.qChainKey && a.dbChainKey == b.dbChainKey;
        }), alns.end());
        searchResult.qChainKeys = qChainKeys;
        searchResult.dbChainKeys = dbChainKeys;
        searchResult.qResidueLen = qResLen;
        searchResult.dbResidueLen = dbResLen;
        searchResult.dropInvalid(monomerIncludeMode);
    }

    void reserveAligner(const Assignment &assignment) {
        // an assignment can not match more residues than the smaller complex has
        const unsigned int needed = std::min(assignment.qResidueLength, assignment.dbResidueLength) + maxChainLen;
        if (maxResLen < needed) {
            maxResLen = needed;
            tmAligner.reset(new TMaligner(maxResLen, false, true, false));
        }
    }

    int getThreads() const {
        return threads;
    }

    std::vector<AssignmentCandidate> getCandidates(const SearchResult &searchResult, float chainTmThr, int covMode) {
        ChainAssigner chainAssigner(searchResult, minAssignedChainsRatio, threads, minAlignedChains);
        chainAssigner.setChainTmSeeding(chainTmThr, covMode);
        chainAssigner.setCopies(qCopies, dbCopies);
        std::vector<AssignmentCandidate> candidates = chainAssigner.getMappings();
        chainAssigner.refineTransforms(candidates);
        return candidates;
    }

    static void buildAssignment(const SearchResult &searchResult, const cluster_t &mapping, Assignment &assignment) {
        assignment = Assignment(searchResult.qResidueLen, searchResult.dbResidueLen);
        size_t matches = 0;
        for (auto alnIdx : mapping) {
            matches += searchResult.alnVec[alnIdx].matches;
        }
        assignment.reserveCoordinates(matches);
        for (auto alnIdx : mapping) {
            assignment.appendChainToChainAln(searchResult, searchResult.alnVec[alnIdx]);
        }
    }

    bool scoreAssignment(Assignment &assignment) {
        // idle threads help with the TM-score of a long alignment, keep others from claiming them meanwhile
        const int helpers = assignment.matches >= MIN_MATCHES_FOR_HELPERS ? claimSpareThreads(threads - 1) : 0;
        reserveAligner(assignment);
        const bool scored = assignment.getTmScore(*tmAligner);
        releaseSpareThreads(helpers);
        if (!scored) {
            return false;
        }
        assignment.updateResultToWriteLines();
        return true;
    }

    void getAssignments(const SearchResult &searchResult, std::vector<Assignment> &assignments) {
        ChainAssigner chainAssigner(searchResult, minAssignedChainsRatio, threads, minAlignedChains);
        chainAssigner.setCopies(qCopies, dbCopies);
        for (const cluster_t &mapping : chainAssigner.selectDifferent(chainAssigner.getMappings())) {
            Assignment assignment;
            buildAssignment(searchResult, mapping, assignment);
            // matches==0 ? skip
            if (!scoreAssignment(assignment)) {
                continue;
            }
            assignment.releaseCoordinates();
            assignments.emplace_back(std::move(assignment));
        }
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
    const int minAlignedChains;
    // for chain-to-chain alignments, the first one belongs to this thread, the others to the spare threads it claims
    std::vector<std::unique_ptr<TMaligner>> aligners;
    // for assignments
    std::unique_ptr<TMaligner> tmAligner;
    unsigned int maxChainLen;
    unsigned int maxResLen;
    Coordinate16 caCoords;
    // chain copies of the current complex pair, empty for small pairs
    ChainCopies qCopies;
    ChainCopies dbCopies;

    // The same alignment between other copies of the two chains. TM-score and matches do not change, the
    // superposition moves along with the chains.
    ChainToChainAln copyAlignment(const ChainToChainAln &first, const AlnLine &line, unsigned int qChainKey, unsigned int dbPool) const {
        ChainToChainAln aln = first;
        aln.line = line.line;
        aln.qChainKey = qChainKey;
        aln.dbChainKey = line.dbChainKey;
        aln.qPool = line.qIdx;
        aln.dbPool = dbPool;
        const RigidTransform moveQ = compose(qCopies.fromShape[aln.qPool], inverse(qCopies.fromShape[first.qPool]));
        const RigidTransform moveDb = compose(dbCopies.fromShape[first.dbPool], inverse(dbCopies.fromShape[aln.dbPool]));
        aln.superposition = compose(compose(moveQ, first.superposition), moveDb);
        return aln;
    }

    // Finds the lines with the same alignment between copies of the same two chains. firstLines gets the
    // first line of every such group and copyOf the group of every line.
    template <typename GetDbIdx>
    void findCopiedLines(const AlnLine *lines, size_t lineNum, int threadNum, const GetDbIdx &getDbIdx,
                         std::vector<size_t> &firstLines, std::vector<unsigned int> &copyOf) const {
        struct Shard {
            std::mutex mutex;
            // group number in the shard by the two chain shapes and the alignment
            std::unordered_map<std::string, unsigned int> groups;
            std::vector<size_t> firstLine;
        };
        const size_t SHARDS = 256;
        std::vector<Shard> shards(SHARDS);
        copyOf.resize(lineNum);
#pragma omp parallel num_threads(threadNum) if (threadNum > 1)
        {
            std::string key;
#pragma omp for schedule(static)
            for (size_t i = 0; i < lineNum; i++) {
                const unsigned int shapes[2] = {qCopies.shape[lines[i].qIdx], dbCopies.shape[getDbIdx(lines[i].dbChainKey)]};
                key.assign((const char *) shapes, sizeof(shapes));
                // the positions, lengths and backtrace are the columns 5 to 11
                const char *start = lines[i].line;
                const char *end = start;
                const char *limit = start + MAX_ALN_LINE_LEN - 1;
                int column = 0;
                for (; end < limit && *end != '\n' && *end != '\0'; end++) {
                    if (*end == '\t') {
                        column++;
                        if (column == 4) {
                            start = end + 1;
                        } else if (column == 11) {
                            break;
                        }
                    }
                }
                key.append(start, end);
                const size_t shardIdx = std::hash<std::string>()(key) % SHARDS;
                Shard &shard = shards[shardIdx];
                std::lock_guard<std::mutex> lock(shard.mutex);
                const unsigned int group = shard.groups.emplace(key, (unsigned int) shard.groups.size()).first->second;
                if (group == shard.firstLine.size()) {
                    shard.firstLine.push_back(i);
                } else {
                    shard.firstLine[group] = std::min(shard.firstLine[group], i);
                }
                copyOf[i] = (unsigned int) (group * SHARDS + shardIdx);
            }
        }
        // number the groups by their first line
        for (size_t s = 0; s < SHARDS; s++) {
            firstLines.insert(firstLines.end(), shards[s].firstLine.begin(), shards[s].firstLine.end());
        }
        std::sort(firstLines.begin(), firstLines.end());
        for (size_t s = 0; s < SHARDS; s++) {
            for (size_t g = 0; g < shards[s].firstLine.size(); g++) {
                size_t &first = shards[s].firstLine[g];
                first = std::lower_bound(firstLines.begin(), firstLines.end(), first) - firstLines.begin();
            }
        }
#pragma omp parallel for schedule(static) num_threads(threadNum) if (threadNum > 1)
        for (size_t i = 0; i < lineNum; i++) {
            copyOf[i] = (unsigned int) shards[copyOf[i] % SHARDS].firstLine[copyOf[i] / SHARDS];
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
    void prepareInterface() {
        if (!interfaceReady_) {
            computeInterfaceRegion();
            interfaceReady_ = true;
        }
    }

    // Adds the assignment to tCompBestAssignment if it passes. A trial only checks the chain TM-scores, the
    // coverage and the interface lDDT, with the superposition of the assigner instead of the one of TMaligner.
    bool filterAssignment(
        unsigned int assignmentId,
        Assignment &assignment,
        std::map<unsigned int, std::vector<Assignment>> &tCompBestAssignment,
        chainKeyToComplexId_t &dbChainKeyToComplexIdMap,
        complexIdToChainKeys_t &dbComplexIdToChainKeysMap,
        bool trial = false
    )
    {
        prepareInterface();
        unsigned int tComplexId = 0;
        unsigned int qalnlen = 0;
        unsigned int talnlen = 0;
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

        if (alnChainNum < (size_t)par_.minAlignedChains)
            return false;

        unsigned int dbChainNum = 0;

        for (size_t i = 0; i < alnChainNum; i++) {

            const unsigned int &qKey = assignment.chainToChainResults[i].first;
            const Matcher::result_t res = Matcher::parseAlignmentRecord(assignment.chainToChainResults[i].second.c_str(), true);

            unsigned int tChainKey = res.dbKey;
            tComplexId = dbChainKeyToComplexIdMap.at(tChainKey);

            qalnlen += abs(res.qEndPos - res.qStartPos) + 1;
            talnlen += abs(res.dbEndPos - res.dbStartPos) + 1;

            qChainLengths[i] = res.qLen;
            dbChainLengths[i] = res.dbLen;
            backtraceVec[i] = res.backtrace;
            qStartPosVec[i] = res.qStartPos;
            dbStartPosVec[i] = res.dbStartPos;

            dbChainNum = dbComplexIdToChainKeysMap.at(tComplexId).size();
            qidxToqChainKey[i] = qKey;
        }

        // check if multimer tm matches the threshold parameter
        if (trial) {
            // the multimer tm is not computed yet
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
        if(! Util::hasCoverage(par_.covThr, par_.covMode, qCov, tCov)){
            return false;
        }
        if (par_.filtChainTmThr > 0 && par_.covMode == Parameters::COV_MODE_BIDIRECTIONAL && (dbChainNum != qChainKeys_.size() || dbChainNum != alnChainNum)) {
            return false;
        }
        computeChainTms(assignment, qChainLengths, dbChainLengths, qTMscores, dbTMscores);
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
            return false;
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
                std::vector<unsigned int>& qChainInterfaceVec =  qInterfaceVec_[qChainKeyTochainIdx_.at(qidxToqChainKey[qidx])];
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
        tCompBestAssignment[tComplexId].push_back(std::move(assignment));
        return true;
    }

    void computeChainTms(Assignment &assignment, const std::vector<int> &qChainLengths, const std::vector<int> &dbChainLengths,
                         std::vector<float> &qTMscores, std::vector<float> &dbTMscores) const {
        // chain by chain tmscore
        size_t start = 0;
        for (size_t qidx = 0; qidx < assignment.matchLenVec.size(); qidx++) {
            const unsigned int matchLen = assignment.matchLenVec[qidx];
            Coordinates tmt(matchLen), tchain(matchLen);
            std::copy_n(&assignment.dbCaXVec[start], matchLen, tchain.x);
            std::copy_n(&assignment.dbCaYVec[start], matchLen, tchain.y);
            std::copy_n(&assignment.dbCaZVec[start], matchLen, tchain.z);
            BasicFunction::do_rotation(tchain, tmt, matchLen, assignment.tmResult.t, assignment.tmResult.u);
            const ChainTmScale scale(qChainLengths[qidx], dbChainLengths[qidx]);
            float tmSum = 0;
            for (unsigned int i = 0; i < matchLen; i++) {
                const float dist = BasicFunction::dist(assignment.qCaXVec[start + i], assignment.qCaYVec[start + i], assignment.qCaZVec[start + i], tmt.x[i], tmt.y[i], tmt.z[i]);
                tmSum += scale.term(dist);
            }
            qTMscores[qidx] = tmSum / qChainLengths[qidx];
            dbTMscores[qidx] = tmSum / dbChainLengths[qidx];
            start += matchLen;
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

// number of common elements of two sorted vectors, stops counting at maxCount
static size_t countShared(const std::vector<unsigned int> &a, const std::vector<unsigned int> &b, size_t maxCount) {
    size_t i = 0, j = 0, shared = 0;
    while (i < a.size() && j < b.size() && shared < maxCount) {
        shared += a[i] == b[j];
        const bool nextA = a[i] <= b[j], nextB = b[j] <= a[i];
        i += nextA;
        j += nextB;
    }
    return shared;
}

// Checks the candidate mappings of a complex pair with the superpositions of the assigner first. Only the ones
// that pass, and use other chains than the reported ones, are scored by TMaligner.
static void filterComplexPair(
    ComplexScorer &complexScorer,
    ComplexFilter &filter,
    const SearchResult &searchResult,
    std::map<unsigned int, std::vector<Assignment>> &tCompBestAssignment,
    chainKeyToComplexId_t &dbChainKeyToComplexIdMap,
    complexIdToChainKeys_t &dbComplexIdToChainKeysMap,
    unsigned int &assignmentId
) {
    const std::vector<AssignmentCandidate> candidates = complexScorer.getCandidates(searchResult, filter.chainTmThreshold(), filter.covMode());
    if (candidates.empty()) {
        return;
    }
    std::vector<unsigned char> passed(candidates.size(), 1);
    filter.prepareInterface();
    const bool parallel = candidates.size() * searchResult.alnVec.size() >= MIN_SEED_WORK_FOR_THREADS;
    const int extra = parallel ? claimSpareThreads((int) std::min((size_t) complexScorer.getThreads(), candidates.size()) - 1) : 0;
#pragma omp parallel num_threads(1 + extra) if (extra > 0)
    {
        Assignment trial;
#pragma omp for schedule(dynamic, 1)
        for (size_t c = 0; c < candidates.size(); c++) {
            if (!candidates[c].hasTransform) {
                continue;
            }
            ComplexScorer::buildAssignment(searchResult, candidates[c].mapping, trial);
            std::copy_n(candidates[c].tr.R, 9, &trial.tmResult.u[0][0]);
            std::copy_n(candidates[c].tr.T, 3, trial.tmResult.t);
            passed[c] = filter.filterAssignment(assignmentId, trial, tCompBestAssignment, dbChainKeyToComplexIdMap, dbComplexIdToChainKeysMap, true);
        }
    }
    releaseSpareThreads(extra);
    auto chainsOf = [&searchResult](const cluster_t &mapping, std::vector<unsigned int> &q, std::vector<unsigned int> &t) {
        q.clear();
        t.clear();
        for (unsigned int i : mapping) {
            q.push_back(searchResult.alnVec[i].qChainKey);
            t.push_back(searchResult.alnVec[i].dbChainKey);
        }
        std::sort(q.begin(), q.end());
        std::sort(t.begin(), t.end());
    };
    Assignment assignment;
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
        keptQ.push_back(std::move(q));
        keptT.push_back(std::move(t));
        return true;
    };
    // The mappings of a symmetric complex pair are often variants of each other that only differ in a few
    // chains. If one did not pass with its final TM-score, its variants are not scored.
    std::vector<size_t> failed;
    auto isVariantOfFailed = [&](size_t c) {
        const cluster_t &a = candidates[c].classes;
        for (size_t f : failed) {
            const cluster_t &b = candidates[f].classes;
            const size_t shared = countShared(a, b, a.size());
            if (!a.empty() && shared >= MIN_VARIANT_SHARE * std::max(a.size(), b.size())) {
                return true;
            }
        }
        return false;
    };
    std::vector<unsigned int> q, t;
    bool bestTried = false;
    for (size_t c = 0; c < candidates.size(); c++) {
        if (!passed[c]) {
            continue;
        }
        chainsOf(candidates[c].mapping, q, t);
        bool different = true;
        for (size_t k = 0; k < keptQ.size() && different; k++) {
            different = countShared(q, keptQ[k], 1) == 0 || countShared(t, keptT[k], 1) == 0;
        }
        if (!different) {
            continue;
        }
        bestTried |= (c == 0);
        if (isVariantOfFailed(c)) {
            continue;
        }
        if (!scoreAndFilter(candidates[c].mapping)) {
            failed.push_back(c);
        }
    }
    if (keptQ.empty() && !bestTried) {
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
        std::map<unsigned int, std::vector<Assignment>> tCompBestAssignment;
        ComplexScorer complexScorer(q3DiDbr, t3DiDbr, qCaDbr, tCaDbr, thread_idx, minAssignedChainsRatio, monomerIncludeMode, par.threads, par.minAlignedChains);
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
            unsigned int filterAssignmentId = 0;
            // for each db complex with alignments
            for (size_t dbIdx = 0; dbIdx < queryLines.size(); dbIdx++) {
                const unsigned int dbComplexId = dbComplexIndices[queryLines.getDbComplexSlot(dbIdx)];
                complexScorer.getSearchResult(qChainKeys, dbComplexIdToChainKeysMap.at(dbComplexId), queryLines.begin(dbIdx), queryLines.end(dbIdx), searchResult);
                if (searchResult.alnVec.empty()) {
                    searchResult.clear();
                    continue;
                }
                if (useFilter) {
                    filterComplexPair(complexScorer, filter, searchResult, tCompBestAssignment, dbChainKeyToComplexIdMap, dbComplexIdToChainKeysMap, filterAssignmentId);
                } else {
                    complexScorer.getAssignments(searchResult, assignments);
                }
                searchResult.clear();
            }
            SORT_SERIAL(assignments.begin(), assignments.end(), compareAssignment);
            for (unsigned int assignmentId = 0; assignmentId < assignments.size(); assignmentId++) {
                assignments[assignmentId].assignmentId = assignmentId;
            }
            queryChainResults.reset(qChainKeys);
            if (useFilter) {
                for (const auto &pair : tCompBestAssignment) {
                    for (const Assignment &assignment : pair.second) {
                        queryChainResults.add(assignment);
                    }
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
