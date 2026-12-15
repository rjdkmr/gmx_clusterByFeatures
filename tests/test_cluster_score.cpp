#include "../src/cluster_score.h"

#include <cassert>
#include <limits>

int main()
{
    ClusterScoreSelection selection = select_cluster_score({0.4, 0.7, 0.5, 0.8, 0.3}, true);
    assert(selection.clusterCount == 5 && !selection.usedAlternative);
    selection = select_cluster_score({0.6, 0.3, 0.5, 0.2, 0.7}, false);
    assert(selection.clusterCount == 5 && !selection.usedAlternative);
    selection = select_cluster_score({0.1, 0.7, 0.5, 0.7, 0.2}, true);
    assert(selection.clusterCount == 3 && !selection.usedAlternative);

    selection = select_cluster_score({0.9, 0.4, 0.7, 0.5, 0.8, 0.2}, true);
    assert(selection.clusterCount == 6 && selection.usedAlternative);
    selection = select_cluster_score({0.1, 0.6, 0.3, 0.7, 0.2, 0.9}, false);
    assert(selection.clusterCount == 6 && selection.usedAlternative);

    selection = select_cluster_score({0.9, 0.3, 0.7, 0.7, 0.2}, true);
    assert(selection.clusterCount == 4 && selection.usedAlternative);
    selection = select_cluster_score({0.1, 0.8, 0.3, 0.3, 0.9}, false);
    assert(selection.clusterCount == 4 && selection.usedAlternative);
    selection = select_cluster_score({0.9, 0.3, 0.7}, true);
    assert(selection.clusterCount == 2 && !selection.usedAlternative);
    selection = select_cluster_score({0.9, 0.8, 0.7}, true);
    assert(selection.clusterCount == 2 && !selection.usedAlternative);
    selection = select_cluster_score({0.8}, true);
    assert(selection.clusterCount == 2 && !selection.usedAlternative);
    assert(select_cluster_score({}, true).clusterCount == 0);
    assert(select_cluster_score({0.9, std::numeric_limits<double>::quiet_NaN()}, true).clusterCount == 0);
}
