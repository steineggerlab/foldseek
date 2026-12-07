#include <string.h>

#include <vector>
#include <cmath>
#include "structureto12st.h"

StructureTo12St::StructureTo12St(){
}

// as StructureTo3DiBase::replaceCBWithVirtualCenter, with the 12-state virtual center parameters
void StructureTo12St::replaceCBWithVirtualCenter(Vec3 * ca, Vec3 * n,
                                Vec3 * c, Vec3 * cb, const size_t len){
    // fill in missing CB positions; the virtual centers are stored separately, cb keeps the C-betas
    virtualCenter.resize(len);
    for (size_t i = 0; i < len; i++){
        Vec3 cbPos = cb[i];
        if (std::isnan(cb[i].x)){
            cbPos = approxCBetaPosition(ca[i], n[i], c[i]);
            cb[i] = cbPos;
        }
        Vec3 virtCenter = calcVirtualCenter(ca[i], cbPos, n[i],
                Alphabet12St::VIRTUAL_CENTER.alpha,
                Alphabet12St::VIRTUAL_CENTER.beta,
                Alphabet12St::VIRTUAL_CENTER.d);
        virtualCenter[i] = virtCenter;
    }
}
void StructureTo12St::findResiduePartners(std::vector<int> & partnerIdx, std::vector<double> & partnerDistances,
                                          Vec3 * ca, std::vector<Vec3> & virtualCenter, std::vector<bool> & validMask, const size_t n){
    // Pick for each residue as partner the residue whose C-alpha is closest to its virtual center,
    // and keep that distance as a feature. Ignore the first/last and invalid residues.
    for(size_t i = 1; i < n - 1; i++){
        if (!validMask[i]){
            continue;
        }

        double minDistance = INFINITY;
        for(size_t j = 1; j < n - 1; j++){
            if (i != j && validMask[j]){
                double dist = calcDistanceBetween(virtualCenter[i], ca[j]);
                if (dist < minDistance){
                    minDistance = dist;
                    partnerIdx[i] = static_cast<int>(j);
                }
            }
        }
        partnerDistances[i] = minDistance;

        if (partnerIdx[i] == -1){  // no partner found
            validMask[i] = 0;
        }
    }
}

// Describe interaction of residue i and j
StructureTo12St::Feature StructureTo12St::calcFeatures(Vec3 *, int i, int j){
    double features[Alphabet12St::FEATURE_CNT];
    features[0] = copysign(log(fabs(j - i) + 1), j - i );
    features[1] = partnerDistances[i];
    return Feature(features);
}

void StructureTo12St::calcConformationDescriptors(std::vector<Feature> & features, std::vector<int> & partnerIdx,
                                                 Vec3 * ca, std::vector<bool> & mask,
                                                 const size_t len){
    for (size_t i = 1; i < len - 1; i++){
        int j = partnerIdx[i];
        if (mask[i] && mask[j]){
            features[i] = calcFeatures(ca, i, j);
        } else {
            mask[i] = 0;
        }
    }

    // The first and last residue are always masked.
    mask[0] = 0;
    mask[len - 1] = 0;
}

void StructureTo12St::predictStates(std::vector<char> & states, std::vector<Feature> & features,
                                     std::vector<bool> & mask, const size_t len){
    // state = argmax over the 12 states of W * features + bias
    for (size_t i = 0; i < len; i++){
        if (mask[i]){
            double maxLogit = -INFINITY;
            char maxState = Alphabet12St::INVALID_STATE;

            for (size_t state = 0; state < Alphabet12St::STATE_CNT; state++){
                double logit = Alphabet12St::LAYER1_BIAS[state];
                for (size_t feat = 0; feat < Alphabet12St::FEATURE_CNT; feat++){
                    logit += Alphabet12St::LAYER1_W[state][feat] * features[i].f[feat];
                }

                if (logit > maxLogit){
                    maxLogit = logit;
                    maxState = static_cast<char>(state);
                }
            }
            states[i] = maxState;
        } else {
            states[i] = Alphabet12St::INVALID_STATE;
        }
    }
}

char * StructureTo12St::structure2states(Vec3 * ca, Vec3 * n,
                                        Vec3 * c, Vec3 * cb,
                                        size_t len){
    features.clear();
    states.clear();
    partnerIdx.clear();
    partnerDistances.clear();
    mask.clear();
    virtualCenter.clear();

    if(len > features.size()){
        features.resize(len);
        states.resize(len);
        partnerIdx.resize(len);
        partnerDistances.resize(len);
        mask.resize(len);
    }
    std::fill(partnerIdx.begin(), partnerIdx.begin() + len, -1);
    std::fill(partnerDistances.begin(), partnerDistances.begin() + len, INFINITY);

    replaceCBWithVirtualCenter(ca, n, c, cb, len);
    createResidueMask(mask, ca, n, c, len);
    findResiduePartners(partnerIdx, partnerDistances, ca, virtualCenter, mask, len);
    calcConformationDescriptors(features, partnerIdx, ca, mask, len);
    predictStates(states, features, mask, len);

    return states.data();
}
