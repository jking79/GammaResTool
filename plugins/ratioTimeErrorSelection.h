#ifndef GammaResTool_ratioTimeErrorSelection_h
#define GammaResTool_ratioTimeErrorSelection_h

#include <cmath>

namespace gammares {

// Match the ratio calibration selection, including its strict lower bound.
// This operates on the stored EcalRecHit timeError, in ns.
inline bool passesRatioTimeError(float error, bool isEB, bool gainSwitched) {
    const float minimum = isEB ? (gainSwitched ? 0.60f : 0.61f)
                               : (gainSwitched ? 1.00f : 1.01f);
    return std::isfinite(error) && error > minimum && error <= 900.0f;
}

} // namespace gammares

#endif
