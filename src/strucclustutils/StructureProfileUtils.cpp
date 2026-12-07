#include "StructureProfileUtils.h"

#include <cstdlib>
#include <string>
#include <vector>

#include "DBReader.h"
#include "DBWriter.h"
#include "BaseMatrix.h"
#include "SubstitutionMatrix.h"
#include "FileUtil.h"
#include "StructureUtil.h"
#include "structureto12st.h"

namespace {

// As on master: the 3Di profile uses 0.1, or with --e-profile set, the 0.001 of the amino acid profile.
// The 12-state profile follows the 3Di one.
double structureProfileEval(LocalParameters &par) {
    return par.PARAM_E_PROFILE.wasSet ? 0.001 : 0.1;
}

std::string createProfileParameters(LocalParameters &par,
                                    const std::string &matrixFile,
                                    const MultiParam<PseudoCounts> &pca,
                                    const MultiParam<PseudoCounts> &pcb,
                                    int compBiasCorrection,
                                    float compBiasCorrectionScale,
                                    int maskProfile,
                                    float maskProb,
                                    double evalProfile,
                                    bool forceEvalProfile,
                                    bool syncEvalThrWhenUnset,
                                    const MultiParam<NuclAA<int> > *gapOpenOverride = NULL,
                                    const MultiParam<NuclAA<int> > *gapExtendOverride = NULL) {
    const std::string savedScoringMatrixFile = par.scoringMatrixFile.values.aminoacid();
    const std::string savedSeedScoringMatrixFile = par.seedScoringMatrixFile.values.aminoacid();
    const MultiParam<PseudoCounts> savedPca = par.pca;
    const MultiParam<PseudoCounts> savedPcb = par.pcb;
    const int savedCompBiasCorrection = par.compBiasCorrection;
    const float savedCompBiasCorrectionScale = par.compBiasCorrectionScale;
    const int savedMaskProfile = par.maskProfile;
    const float savedMaskProb = par.maskProb;
    const double savedEvalProfile = par.evalProfile;
    const double savedEvalThr = par.evalThr;
    const MultiParam<NuclAA<int> > savedGapOpen = par.gapOpen;
    const MultiParam<NuclAA<int> > savedGapExtend = par.gapExtend;

    par.scoringMatrixFile = matrixFile;
    par.seedScoringMatrixFile = matrixFile;
    par.pca = pca;
    par.pcb = pcb;
    par.compBiasCorrection = compBiasCorrection;
    par.compBiasCorrectionScale = compBiasCorrectionScale;
    par.maskProfile = maskProfile;
    par.maskProb = maskProb;
    if (forceEvalProfile) {
        par.evalProfile = evalProfile;
    } else if (syncEvalThrWhenUnset && par.PARAM_E_PROFILE.wasSet == false) {
        par.evalProfile = evalProfile;
        par.evalThr = evalProfile;
    }
    if (gapOpenOverride != NULL) {
        par.gapOpen = *gapOpenOverride;
    }
    if (gapExtendOverride != NULL) {
        par.gapExtend = *gapExtendOverride;
    }

    const std::string profilePar = par.createParameterString(par.result2structprofilebase);

    par.scoringMatrixFile = savedScoringMatrixFile;
    par.seedScoringMatrixFile = savedSeedScoringMatrixFile;
    par.pca = savedPca;
    par.pcb = savedPcb;
    par.compBiasCorrection = savedCompBiasCorrection;
    par.compBiasCorrectionScale = savedCompBiasCorrectionScale;
    par.maskProfile = savedMaskProfile;
    par.maskProb = savedMaskProb;
    par.evalProfile = savedEvalProfile;
    par.evalThr = savedEvalThr;
    par.gapOpen = savedGapOpen;
    par.gapExtend = savedGapExtend;

    return profilePar;
}

}

ResolvedStructureProfileDbs resolveStructureProfileDbs(LocalParameters &par,
                                                       const std::string &db2NoIndexName) {
    ResolvedStructureProfileDbs resolved;
    resolved.ssInputDb = par.db1 + "_ss";
    resolved.ssTargetDb = db2NoIndexName + "_ss";

    const bool packedInput3Di12St = FileUtil::fileExists((resolved.ssInputDb + ".dbtype").c_str())
        && StructureUtil::is3Di12StDb(FileUtil::parseDbType(resolved.ssInputDb.c_str()));
    const bool packedTarget3Di12St = FileUtil::fileExists((resolved.ssTargetDb + ".dbtype").c_str())
        && StructureUtil::is3Di12StDb(FileUtil::parseDbType(resolved.ssTargetDb.c_str()));

    if (db2NoIndexName != par.db2) {
        // the 12-state profile reads the target's packed _ss DB, which an index doesn't provide
        if (packedInput3Di12St && packedTarget3Di12St) {
            Debug(Debug::WARNING) << "The target is an index: building 3Di and amino acid profiles only, without the 12-state alphabet\n";
        }
        return resolved;
    }
    if (packedInput3Di12St) {
        resolved.ss12InputDb = resolved.ssInputDb;
    } else if (FileUtil::fileExists((par.db1 + "_ss12.dbtype").c_str())) {
        resolved.ss12InputDb = par.db1 + "_ss12";
    }
    if (packedTarget3Di12St) {
        resolved.ss12TargetDb = resolved.ssTargetDb;
    }

    return resolved;
}

std::string createAaProfileParameters(LocalParameters &par) {
    return createProfileParameters(par,
                                   "blosum62.out",
                                   MultiParam<PseudoCounts>(PseudoCounts(1.1, 1.4)),
                                   MultiParam<PseudoCounts>(PseudoCounts(4.1, 5.8)),
                                   1,
                                   1.0f,
                                   1,
                                   0.9f,
                                   0.001,
                                   true,
                                   false);
}

std::string create3DiProfileParameters(LocalParameters &par) {
    return createProfileParameters(par,
                                   "3di.out",
                                   MultiParam<PseudoCounts>(PseudoCounts(1.4, 1.4)),
                                   MultiParam<PseudoCounts>(PseudoCounts(1.5, 1.5)),
                                   0,
                                   1.0f,
                                   0,
                                   0.9f,
                                   structureProfileEval(par),
                                   par.PARAM_E_PROFILE.wasSet,
                                   true);
}

std::string create12StateProfileParameters(LocalParameters &par, const std::string &matrixFile) {
    const std::string matrixAlias = matrixFile;
    const MultiParam<NuclAA<int> > gapOpen(NuclAA<int>(11, par.gapOpen.values.nucleotide()));
    const MultiParam<NuclAA<int> > gapExtend(NuclAA<int>(1, par.gapExtend.values.nucleotide()));
    par.profileAuxChannel = 1;
    const std::string params = createProfileParameters(par,
                                   matrixAlias,
                                   MultiParam<PseudoCounts>(PseudoCounts(1.4, 1.4)),
                                   MultiParam<PseudoCounts>(PseudoCounts(1.5, 1.5)),
                                   0,
                                   1.0f,
                                   0,
                                   0.9f,
                                   structureProfileEval(par),
                                   par.PARAM_E_PROFILE.wasSet,
                                   true,
                                   &gapOpen,
                                   &gapExtend);
    par.profileAuxChannel = 0;
    return params;
}
