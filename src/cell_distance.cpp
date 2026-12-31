#include <Rcpp.h>
#include <climits>
#include <cmath>
#include <cstdint>
#include <future>
#include <map>
#include <vector>
using namespace Rcpp;
using Cell = std::pair<int64_t, int64_t>;

namespace {
struct MatrixSlots {
    IntegerVector p, rows;
    NumericVector values;

    explicit MatrixSlots(int n) : p(n + 1) {}

    void allocate(int n) {
        double total = 0;
        for (int j = 1; j <= n; ++j) {
            total += p[j];
            if (total > INT_MAX)
                stop("Too many entries for a dgCMatrix. Reduce the range or the number of cells.");
            p[j] = static_cast<int>(total);
        }
        rows = IntegerVector(no_init(p[n]));
        values = NumericVector(no_init(p[n]));
    }

    S4 matrix(int n) const {
        S4 result("dgCMatrix");
        result.slot("Dim") = IntegerVector::create(n, n);
        result.slot("p") = IntegerVector(p.begin(), p.begin() + n + 1);
        result.slot("i") = rows;
        result.slot("x") = values;
        return result;
    }
};

// Bound the interval between R interrupt checks without launching threads for tiny inputs.
template<class Function>
void processColumns(int n, int threads, Function process) {
    constexpr int blockSize = 16384;
    constexpr int minColumns = 512;
    for (int64_t start = 0; start < n; start += blockSize) {
        checkUserInterrupt();
        int end = std::min<int64_t>(start + blockSize, n);
        int workers = std::min(threads, 1 + int(end - start) / minColumns);
        std::vector<std::future<void>> jobs;
        for (int t = 0; t < workers; ++t) {
            int first = start + (end-start)*t/workers;
            int last = start + (end-start)*(t + 1)/workers;
            if (t + 1 == workers) process(first, last);
            else jobs.emplace_back(std::async(std::launch::async, process, first, last));
        }
        for (auto& job : jobs) job.get();
    }
}
}

// [[Rcpp::export(rng = false)]]
List cellDistanceGraph(NumericMatrix xy, double radius, double width, double ratio,
                       double contact, int threads) {
    if (xy.ncol() != 2 || !(width > 0) || threads < 1 || threads > 6) stop("Invalid graph parameters.");
    const int size = xy.nrow();
    const double* x = xy.begin();
    const double* y = x + size;
    std::map<Cell, std::vector<int>> buckets;
    std::vector<const std::vector<int>*> candidates(size);
    auto cell = [&](int i) {
        return Cell(std::floor(x[i] / width), std::floor(y[i] / width));
    };
    for (int i = 0; i < size; ++i) {
        if (std::isfinite(x[i]) && std::isfinite(y[i]))
            candidates[i] = &buckets[cell(i)];
    }
    // A bucket is at least one search radius wide. Inserting in input order
    // keeps each candidate list sorted as required by compressed columns.
    for (int i = 0; i < size; ++i) {
        if (!candidates[i]) continue;
        Cell key = cell(i);
        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                auto b = buckets.find({key.first + dx, key.second + dy});
                if (b != buckets.end()) b->second.push_back(i);
            }
        }
    }

    MatrixSlots distances(size), contacts(size);
    int n = size;
    for (bool fill : {false, true}) {
        // Only the main thread calls R. Workers own disjoint columns.
        int *distancePtr = distances.p.begin(), *contactPtr = contacts.p.begin();
        int *distanceRows = distances.rows.begin(), *contactRows = contacts.rows.begin();
        double *distanceValues = distances.values.begin(), *contactValues = contacts.values.begin();
        auto process = [&](int first, int last) {
            for (int j = first; j < last; ++j) {
                int distancePos = fill ? distancePtr[j] : 0;
                int contactPos = fill ? contactPtr[j] : 0;
                auto addContact = [&](int i) {
                    if (fill) {
                        if (contactPos >= contactPtr[j + 1]) throw std::runtime_error("Contact count changed");
                        contactRows[contactPos] = i;
                        contactValues[contactPos] = 1;
                    }
                    ++contactPos;
                };
                if (!candidates[j]) {
                    addContact(j);
                } else {
                    for (int i : *candidates[j]) {
                        if (i == j) {
                            addContact(j);
                            continue;
                        }
                        double dx = x[i] - x[j], dy = y[i] - y[j];
                        double d = std::sqrt(dx * dx + dy * dy);
                        if (!(d > 0 && d <= radius)) continue;
                        double scaled = d * ratio;
                        if (fill) {
                            if (distancePos >= distancePtr[j + 1]) throw std::runtime_error("Distance count changed");
                            distanceRows[distancePos] = i;
                            distanceValues[distancePos] = scaled;
                        }
                        ++distancePos;
                        if (scaled <= contact) addContact(i);
                    }
                }
                if (fill && (distancePos != distancePtr[j + 1] || contactPos != contactPtr[j + 1]))
                    throw std::runtime_error("Incomplete graph column");
                if (!fill) {
                    distancePtr[j + 1] = distancePos;
                    contactPtr[j + 1] = contactPos;
                }
            }
        };
        processColumns(n, threads, process);
        if (!fill) {
            // Preserve the dimensions inferred by sparseMatrix from retained pairs.
            while (n && distancePtr[n] == 0) --n;
            distances.allocate(n);
            contacts.allocate(n);
        }
    }
    return List::create(_["d.spatial"] = distances.matrix(n),
                        _["adj.contact"] = contacts.matrix(n));
}
