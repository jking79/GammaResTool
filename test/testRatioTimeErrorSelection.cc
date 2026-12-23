#include "../plugins/ratioTimeErrorSelection.h"

#include <cassert>
#include <cmath>
#include <limits>
#include <initializer_list>

int main() {
    const float infinity = std::numeric_limits<float>::infinity();
    const float nan = std::numeric_limits<float>::quiet_NaN();
    for (bool isEB : {false, true}) {
        for (bool switched : {false, true}) {
            const float minimum = isEB ? (switched ? 0.60f : 0.61f)
                                       : (switched ? 1.00f : 1.01f);
            assert(!gammares::passesRatioTimeError(minimum, isEB, switched));
            assert(!gammares::passesRatioTimeError(std::nextafter(minimum, -infinity), isEB, switched));
            assert(gammares::passesRatioTimeError(std::nextafter(minimum, infinity), isEB, switched));
            assert(gammares::passesRatioTimeError(900.0f, isEB, switched));
            assert(!gammares::passesRatioTimeError(std::nextafter(900.0f, infinity), isEB, switched));
            assert(!gammares::passesRatioTimeError(0.0f, isEB, switched));
            assert(!gammares::passesRatioTimeError(-1.0f, isEB, switched));
            assert(!gammares::passesRatioTimeError(infinity, isEB, switched));
            assert(!gammares::passesRatioTimeError(-infinity, isEB, switched));
            assert(!gammares::passesRatioTimeError(nan, isEB, switched));
        }
    }
    // Explicitly distinguish EB/EE and switched/unswitched thresholds.
    assert(gammares::passesRatioTimeError(0.605f, true, true));
    assert(!gammares::passesRatioTimeError(0.605f, true, false));
    assert(gammares::passesRatioTimeError(1.005f, false, true));
    assert(!gammares::passesRatioTimeError(1.005f, false, false));
    assert(gammares::passesRatioTimeError(0.8f, true, false));
    assert(!gammares::passesRatioTimeError(0.8f, false, false));
}
