#ifndef GMX_CLUSTERBYFEATURES_CLUSTER_SCORE_H
#define GMX_CLUSTERBYFEATURES_CLUSTER_SCORE_H

#include <cmath>
#include <cstddef>
#include <vector>

struct ClusterScoreSelection
{
    int clusterCount;
    bool usedAlternative;
};

// Scores are ordered from two clusters to the maximum cluster count.
inline ClusterScoreSelection select_cluster_score(const std::vector<double> &scores, bool higherIsBetter)
{
    if (scores.empty())
        return {0, false};

    for (double score : scores)
        if (!std::isfinite(score))
            return {0, false};

    const auto better = [higherIsBetter](double left, double right) {
        return higherIsBetter ? left > right : left < right;
    };

    std::size_t best = 0;
    for (std::size_t i = 1; i < scores.size(); ++i)
        if (better(scores[i], scores[best]))
            best = i;

    if (best != 0)
        return {static_cast<int>(best) + 2, false};

    std::size_t alternative = 0;
    for (std::size_t start = 1; start + 1 < scores.size();)
    {
        std::size_t end = start;
        while (end + 1 < scores.size() && scores[end + 1] == scores[start])
            ++end;

        if (end + 1 < scores.size() && better(scores[start], scores[start - 1])
            && better(scores[end], scores[end + 1])
            && (alternative == 0 || better(scores[start], scores[alternative])))
            alternative = start;

        start = end + 1;
    }

    return alternative == 0 ? ClusterScoreSelection{2, false}
                            : ClusterScoreSelection{static_cast<int>(alternative) + 2, true};
}

#endif
