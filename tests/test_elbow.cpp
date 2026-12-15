#include "../src/elbow.h"

#include <cassert>
#include <limits>

int main()
{
    assert(find_ssr_sst_elbow({0, 80, 90, 95, 98}) == 2);
    assert(find_ssr_sst_elbow({0, 30, 80, 90, 95}) == 3);
    assert(find_ssr_sst_elbow({0, 25, 50, 75, 100}) == 0);
    assert(find_ssr_sst_elbow({0, 29, 50, 75, 100}) == 0);
    assert(find_ssr_sst_elbow({0, 31, 50, 75, 100}) == 2);
    assert(find_ssr_sst_elbow({0, 0, 0, 0}) == 0);
    assert(find_ssr_sst_elbow({0, 50}) == 0);
    assert(find_ssr_sst_elbow({0, 80, 79, 90}) == 0);
    assert(find_ssr_sst_elbow({0, std::numeric_limits<double>::quiet_NaN(), 100}) == 0);
}
