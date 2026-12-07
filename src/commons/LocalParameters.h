#ifndef LOCALPARAMETERS_H
#define LOCALPARAMETERS_H

#include <Parameters.h>

const int CITATION_FOLDSEEK = CITATION_END;
const int CITATION_FOLDSEEK_MULTIMER = CITATION_FOLDSEEK << 1;
const int CITATION_PROSTT5 = CITATION_FOLDSEEK << 2;
const int CITATION_LOLALIGN = CITATION_FOLDSEEK << 3;
const int CITATION_FOLDSEEK_INTERFACE = CITATION_FOLDSEEK << 4;
const int CITATION_STRUCTTY = CITATION_FOLDSEEK << 5;

struct FoldSeekDbValidator : public DbValidator {
    static std::vector<int> tmscore;
    static std::vector<int> cadb;
    static std::vector<int> flatfileStdinAndFolder;
    static std::vector<int> flatfileAndFolder;

};

class LocalParameters : public Parameters {
public:
    LocalParameters();
    static LocalParameters& getLocalInstance() {
        if (instance == NULL) {
            initParameterSingleton();
        }
        return static_cast<LocalParameters&>(LocalParameters::getInstance());
    }

    static const int DBTYPE_CA_ALPHA;
    static const int DBTYPE_TMSCORE;

    // Foldseek specific extended db types
    // mmseqs allocates upwards from 1<<1, child projects should allocate downwards from 1<<14
    static const unsigned int DBTYPE_EXTENDED_INTERFACE = 1u << 14;
    static const unsigned int DBTYPE_EXTENDED_LOLALIGN = 1u << 13;

    static const int ALIGNMENT_TYPE_3DI = 0;
    static const int ALIGNMENT_TYPE_TMALIGN = 1;
    static const int ALIGNMENT_TYPE_3DI_AA = 2;
    static const int ALIGNMENT_TYPE_LOLALIGN = 3;

    static const int STRUCTTY_MODE_PROTEIN = 0;
    static const int STRUCTTY_MODE_CHAIN = 1;
    static const int STRUCTTY_MODE_RAINBOW = 2;
    static const int STRUCTTY_MODE_PLDDT = 3;
    static const int STRUCTTY_MODE_INTERFACE = 4;
    static const int STRUCTTY_MODE_CONSERVATION = 5;
    static const int STRUCTTY_MODE_ALIGN = 6;
    static const int STRUCTTY_MODE_ALIGN_FS = 7;
    static const int STRUCTTY_MODE_ALIGN_NEAR = 8;

    static const int EVALUE_NN_MODE_AUTO = 0;
    static const int EVALUE_NN_MODE_3DI = 1;
    static const int EVALUE_NN_MODE_3DI_12ST = 2;

    static const int TMSCORE_THRESHOLD_MODE_ALIGNMENT = 0;
    static const int TMSCORE_THRESHOLD_MODE_QUERY = 1;
    static const int TMSCORE_THRESHOLD_MODE_TARGET = 2;
    static const int TMSCORE_THRESHOLD_MODE_MIN = 3;

    static const int TMALIGN_HIT_ORDER_AVG = 0;
    static const int TMALIGN_HIT_ORDER_QUERY = 1;
    static const int TMALIGN_HIT_ORDER_TARGET = 2;
    static const int TMALIGN_HIT_ORDER_MIN = 3;
    static const int TMALIGN_HIT_ORDER_MAX = 4;

    static const int CHAIN_MODE_AUTO = 0;
    static const int CHAIN_MODE_ADD = 1;

    static const int MODEL_MODE_AUTO = 0;
    static const int MODEL_MODE_ADD = 1;

    static const int INPUT_COMPRESSION_AUTO = 0;
    static const int INPUT_COMPRESSION_GZIP = 1;
    static const int INPUT_COMPRESSION_ZSTD = 2;

    static const int OUTFMT_QCA = 40;
    static const int OUTFMT_TCA = 41;
    static const int OUTFMT_U = 42;
    static const int OUTFMT_T = 43;
    static const int OUTFMT_ALNTMSCORE = 44;
    static const int OUTFMT_LDDT = 45;
    static const int OUTFMT_LDDT_FULL = 46;
    static const int OUTFMT_RMSD = 47;
    static const int OUTFMT_PROBTP = 48;
    static const int OUTFMT_QTMSCORE = 49;
    static const int OUTFMT_TTMSCORE = 50;
    static const int OUTFMT_QKEY = 69;
    static const int OUTFMT_TKEY = 70;
    // for Foldseek-MM
    static const int OUTFMT_QUERY_COMPLEX = 51;
    static const int OUTFMT_TARGET_COMPLEX = 52;
    static const int OUTFMT_Q_COMPLEX_TMSCORE = 53;
    static const int OUTFMT_T_COMPLEX_TMSCORE = 54;
    static const int OUTFMT_ASSIGN_ID = 55;
    static const int OUTFMT_COMPLEX_U = 56;
    static const int OUTFMT_COMPLEX_T = 57;
    static const int OUTFMT_Q3DI = 58;
    static const int OUTFMT_T3DI = 59;
    static const int OUTFMT_Q3DIALN = 60;
    static const int OUTFMT_T3DIALN = 61;
    static const int OUTFMT_Q_COMPLEX_COV = 62;
    static const int OUTFMT_T_COMPLEX_COV = 63;
    static const int OUTFMT_COMPLEX_QCHAINTMS = 64;
    static const int OUTFMT_COMPLEX_TCHAINTMS = 65;
    static const int OUTFMT_INTERFACE_LDDT =66;
    static const int OUTFMT_COMPLEX_QNAME = 67;
    static const int OUTFMT_COMPLEX_TNAME = 68;
    static const int OUTFMT_GSCORE = 71;
    static const int OUTFMT_Q12ST = 72;
    static const int OUTFMT_T12ST = 73;

    static const int COORD_STORE_MODE_CA_FLOAT = 1;
    static const int COORD_STORE_MODE_CA_DIFF  = 2;
    static const int COORD_STORE_MODE_CA_PLAIN_TEXT  = 3;

    static const unsigned int INDEX_DB_CA_KEY_DB1 = 500;
    static const unsigned int INDEX_DB_CA_KEY_DB2 = 502;

    static const int INDEX_EXCLUDE_NONE = 0;
    static const int INDEX_EXCLUDE_KMER_INDEX = 1 << 0;
    static const int INDEX_EXCLUDE_CA = 1 << 1;

    // convert2pdb
    static const int PDB_OUTPUT_MODE_MULTIMODEL = 0;
    static const int PDB_OUTPUT_MODE_SINGLECHAIN = 1;
    static const int PDB_OUTPUT_MODE_COMPLEX = 2;

    static const int PDB_OUTPUT_FORMAT_PDB = 0;
    static const int PDB_OUTPUT_FORMAT_MMCIF = 1;

    // filter mode
    // static const int FILTER_MODE_INTERFACE  = 0;
    // static const int FILTER_MODE_CONFORMATION = 1;
    // static const int FILTER_MODE_LOOSE = 2;

    // TODO
    static const unsigned int FORMAT_ALIGNMENT_PDB_SUPERPOSED = 5;
    std::vector<MMseqsParameter *> strucclust;
    std::vector<MMseqsParameter *> tmalign;
    std::vector<MMseqsParameter *> structurealign;
    std::vector<MMseqsParameter *> structurerescorediagonal;
    std::vector<MMseqsParameter *> structuresearchworkflow;
    std::vector<MMseqsParameter *> structureclusterworkflow;
    std::vector<MMseqsParameter *> structureclusterupdate;
    std::vector<MMseqsParameter *> databases;
    std::vector<MMseqsParameter *> samplemulambda;
    std::vector<MMseqsParameter *> easystructuresearchworkflow;
    std::vector<MMseqsParameter *> easystructurerbhworkflow;
    std::vector<MMseqsParameter *> easystructureclusterworkflow;
    std::vector<MMseqsParameter *> structurecreatedb;
    std::vector<MMseqsParameter *> compressca;
    std::vector<MMseqsParameter *> scoremultimer;
    std::vector<MMseqsParameter *> multimerclusterworkflow;
    std::vector<MMseqsParameter *> easymultimerclusterworkflow;
    std::vector<MMseqsParameter *> multimersearchworkflow;
    std::vector<MMseqsParameter *> easymultimersearchworkflow;
    std::vector<MMseqsParameter *> createmultimerreport;
    std::vector<MMseqsParameter *> expandmultimer;
    std::vector<MMseqsParameter *> convert2pdb;
    std::vector<MMseqsParameter *> makepaddeddb;
    std::vector<MMseqsParameter *> result2structprofilebase;
    std::vector<MMseqsParameter *> result2structprofile;
    std::vector<MMseqsParameter *> createstructsubdb;
    std::vector<MMseqsParameter *> createstructinterfacedb;
    std::vector<MMseqsParameter *> createinterfacedb;
    std::vector<MMseqsParameter *> createdimerdbworkflow;
    std::vector<MMseqsParameter *> filterdimerdb;
    std::vector<MMseqsParameter *> lolalign;
    std::vector<MMseqsParameter *> interfaceclusterworkflow;
    std::vector<MMseqsParameter *> easyinterfaceclusterworkflow;
    std::vector<MMseqsParameter *> interfacesearchworkflow;
    std::vector<MMseqsParameter *> easyinterfacesearchworkflow;
    std::vector<MMseqsParameter *> structtyworkflow;
    std::vector<MMseqsParameter *> add12st;
    std::vector<MMseqsParameter *> lowconfmembers;
    std::vector<MMseqsParameter *> lowconfquery;

    PARAMETER(PARAM_TMSCORE_THRESHOLD)
    PARAMETER(PARAM_TMSCORE_THRESHOLD_MODE)
    PARAMETER(PARAM_TMALIGN_HIT_ORDER)
    PARAMETER(PARAM_LDDT_THRESHOLD)
    PARAMETER(PARAM_SORT_BY_STRUCTURE_BITS)
    PARAMETER(PARAM_STANDIN_RESCORE)
    PARAMETER(PARAM_STANDIN_SCORE)
    PARAMETER(PARAM_STANDIN_MAX_EVALUE)
    PARAMETER(PARAM_STANDIN_NEW_REGION)
    PARAMETER(PARAM_STANDIN_MIN_SHARED)
    PARAMETER(PARAM_STANDIN_FALLBACK)
    PARAMETER(PARAM_STANDIN_NORM)
    PARAMETER(PARAM_STANDIN_PER_REGION)
    PARAMETER(PARAM_STANDIN_EXPONENT)
    PARAMETER(PARAM_MASK_BFACTOR_THRESHOLD)
    PARAMETER(PARAM_PROFILE_LOWCONF_MEMBERS)
    PARAMETER(PARAM_LOWCONF_MEMBER_MAX)
    PARAMETER(PARAM_PROFILE_LOWCONF_QUERY)
    PARAMETER(PARAM_ALIGNMENT_TYPE)
    PARAMETER(PARAM_CHAIN_NAME_MODE)
    PARAMETER(PARAM_MODEL_NAME_MODE)
    PARAMETER(PARAM_WRITE_MAPPING)
    PARAMETER(PARAM_WRITE_FOLDCOMP)
    PARAMETER(PARAM_TMALIGN_FAST)
    PARAMETER(PARAM_EXACT_TMSCORE)
    PARAMETER(PARAM_N_SAMPLE)
    PARAMETER(PARAM_COORD_STORE_MODE)
    PARAMETER(PARAM_SAVE_RES_INDEX)
    PARAMETER(PARAM_MIN_ASSIGNED_CHAINS_THRESHOLD)
    PARAMETER(PARAM_MONOMER_INCLUDE_MODE)
    PARAMETER(PARAM_CLUSTER_SEARCH)
    PARAMETER(PARAM_FILE_INCLUDE)
    PARAMETER(PARAM_FILE_EXCLUDE)
    PARAMETER(PARAM_INDEX_EXCLUDE)
    PARAMETER(PARAM_MULTIMER_REPORT_MODE)
    PARAMETER(PARAM_MULTIMER_REPORT_MODE_BC_COMPAT)
    PARAMETER(PARAM_EXPAND_MULTIMER_EVALUE)
    PARAMETER(PARAM_EXPAND_MULTIMER_EVALUE_BC_COMPAT)
    PARAMETER(PARAM_INPUT_FORMAT)
    PARAMETER(PARAM_INPUT_COMPRESSION_FORMAT)
    PARAMETER(PARAM_PDB_OUTPUT_MODE)
    PARAMETER(PARAM_PDB_OUTPUT_FORMAT)
    PARAMETER(PARAM_PROSTT5_MODEL)
    PARAMETER(PARAM_MODERNPROST_MODEL)
    PARAMETER(PARAM_MODERNPROST_BATCH)
    PARAMETER(PARAM_DISTANCE_THRESHOLD)
    PARAMETER(PARAM_MIN_INTERFACE_RESIDUE_PER_CHAIN)
    PARAMETER(PARAM_MULTIMER_TM_THRESHOLD)
    PARAMETER(PARAM_CHAIN_TM_THRESHOLD)
    PARAMETER(PARAM_INTERFACE_LDDT_THRESHOLD)
    PARAMETER(PARAM_MIN_ALIGNED_CHAINS)
    PARAMETER(PARAM_MULTIDOMAIN)
    PARAMETER(PARAM_VIEW_RESULTS)
    PARAMETER(PARAM_STRUCTTY_MODE)
    PARAMETER(PARAM_STRUCTTY_SS)
    PARAMETER(PARAM_CANDIDATE_SEEDS)
    PARAMETER(PARAM_REFINE_SEEDS)
    PARAMETER(PARAM_SUBMAT_12ST_SCALE)
    PARAMETER(PARAM_SS_12ST)
    PARAMETER(PARAM_USE_REVERSE_SCORE)
    PARAMETER(PARAM_EVALUE_NN_MODE)
    PARAMETER(PARAM_EVALUE_12ST_PROFILE_COMP)

    float tmScoreThr;
    int tmScoreThrMode;
    int tmAlignHitOrder;
    float lddtThr;
    int sortByStructureBits;
    int standinRescore;
    int standinScore;
    double standinMaxEvalue;
    float standinNewRegion;
    int standinMinShared;
    int standinFallback;
    int standinNorm;
    int standinPerRegion;
    float standinExponent;
    float maskBfactorThreshold;
    int profileLowconfMembers;
    float lowconfMemberMax;
    int profileLowconfQuery;
    int alignmentType;
    int chainNameMode;
    int modelNameMode;
    int writeMapping;
    int writeFoldcomp;
    int tmAlignFast;
    int exactTMscore;
    int nsample;
    int coordStoreMode;
    bool saveResIndex;
    float minAssignedChainsThreshold;
    int monomerIncludeMode;
    int clusterSearch;
    std::string fileInclude;
    std::string fileExclude;
    int indexExclude;
    int multimerReportMode;
    double eValueThrExpandMultimer;
    int inputFormat;
    int inputCompressionFormat;
    int pdbOutputMode;
    int pdbOutputFormat;
    float filtMultTmThr;
    float filtChainTmThr;
    float filtInterfaceLddtThr;
    std::string prostt5Model;
    std::string modernprostModel;
    int modernprostBatch;
    float distanceThreshold;
    int minResidueNum;
    int prostt5SplitLength;
    int minAlignedChains;
    int multiDomain;
    bool viewResults;
    int structtyMode;
    bool structtyShowStructure;
    int candidateSeeds;
    int refineSeeds;
    float submat12stScale;
    int useReverseScore;
    int evalueNNMode;
    int evalue12StProfileComp;

    static std::vector<int> getOutputFormat(
        int formatMode, const std::string &outformat, bool &needSequences, bool &need3Di, bool &needBacktrace, bool &needFullHeaders,
        bool &needLookup, bool &needSource, bool &needTaxonomyMapping, bool &needTaxonomy, bool &needQCa, bool &needTCa, bool &needTMaligner,
        bool &needLDDT
    );

private:
    LocalParameters(LocalParameters const&);
    void operator=(LocalParameters const&);
};
#endif
