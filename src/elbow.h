#ifndef GMX_CLUSTERBYFEATURES_ELBOW_H
#define GMX_CLUSTERBYFEATURES_ELBOW_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

// Ratios are ordered from one cluster to the maximum cluster count.
inline int find_ssr_sst_elbow(const std::vector<double> &ratios)
{
    if (ratios.size() < 3)
        return 0;

    for (double ratio : ratios)
        if (!std::isfinite(ratio))
            return 0;

    const double gain = ratios.back() - ratios.front();
    if (gain <= 1e-6)
        return 0;

    const double tolerance = std::max(1e-7, gain * 1e-6);
    for (std::size_t i = 1; i < ratios.size(); ++i)
        if (ratios[i] < ratios[i - 1] - tolerance)
            return 0;

    double maxDeviation = 0.05;
    int elbow = 0;
    for (std::size_t i = 1; i + 1 < ratios.size(); ++i)
    {
        const double x = static_cast<double>(i) / (ratios.size() - 1);
        const double y = (ratios[i] - ratios.front()) / gain;
        const double deviation = y - x;
        if (deviation > maxDeviation)
        {
            maxDeviation = deviation;
            elbow = static_cast<int>(i) + 1;
        }
    }
    return elbow;
}

#endif
