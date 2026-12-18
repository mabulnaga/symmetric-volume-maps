// Native kernels for the landmark demo of Abulnaga et al., Symmetric Volume Maps.
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef _WIN32
#define SVM_EXPORT __declspec(dllexport)
#else
#define SVM_EXPORT
#endif

using Vec6 = Eigen::Matrix<double, 6, 1>;
using Tet6 = Eigen::Matrix<double, 6, 4>;
using TetGradient = Eigen::Matrix<double, 4, 3, Eigen::RowMajor>;

extern "C" SVM_EXPORT double svm_arap(int vertices, int count, const std::int32_t* cells,
                                      const double* gradients, const double* weights,
                                      const double* points, int post_repair, double* force) {
    int threads = 1;
#ifdef _OPENMP
    threads = std::min(4, omp_get_max_threads());
#endif
    const std::size_t coordinates = 3 * static_cast<std::size_t>(vertices);
    std::vector<double> thread_force(threads * coordinates, 0.);
    double value = 0.;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) reduction(+:value)
#endif
    {
        int rank = 0;
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif
        double* accum = thread_force.data() + rank * coordinates;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int i = 0; i < count; ++i) {
            const auto* ids = cells + 4 * i;
            TetGradient image;
            for (int k = 0; k < 4; ++k) {
                image.row(k) = Eigen::Map<const Eigen::RowVector3d>(points + 3 * ids[k]);
            }
            const Eigen::Map<const TetGradient> grad(gradients + 12 * i);
            const Eigen::Matrix3d jacobian = grad.transpose() * image;
            Eigen::JacobiSVD<Eigen::Matrix3d> svd(jacobian, Eigen::ComputeFullU | Eigen::ComputeFullV);
            Eigen::Matrix3d u = svd.matrixU();
            const auto& v = svd.matrixV();
            Eigen::Vector3d stretch = svd.singularValues();
            if (u.determinant() * v.determinant() < 0.) {
                u.col(2) *= -1.;
                stretch[2] *= -1.;
            }
            Eigen::Vector3d stress;
            for (int k = 0; k < 3; ++k) {
                const double d = stretch[k] - 1.;
                const double d2 = d * d;
                if (post_repair && stretch[k] < .1) {
                    constexpr double scale = 1. / (.9 * .9 * .9 * .9);
                    value += weights[i] * scale * d2 * d2 * d2;
                    stress[k] = 6. * scale * d * d2 * d2;
                } else {
                    value += weights[i] * d2;
                    stress[k] = 2. * d;
                }
            }
            const TetGradient local = weights[i] * grad * u * stress.asDiagonal() * v.transpose();
            for (int k = 0; k < 4; ++k) {
                Eigen::Map<Eigen::RowVector3d>(accum + 3 * ids[k]) += local.row(k);
            }
        }
    }
    std::fill(force, force + coordinates, 0.);
    for (int rank = 0; rank < threads; ++rank) {
        const double* accum = thread_force.data() + rank * coordinates;
        for (std::size_t k = 0; k < coordinates; ++k) force[k] += accum[k];
    }
    return value;
}

template<int N>
bool simplex_candidate(const Tet6& points, const Vec6& query, const std::array<int, N>& ids,
                       double& distance, Eigen::Vector4d& weights) {
    Eigen::Matrix<double, 6, N - 1> edges;
    for (int i = 1; i < N; ++i) edges.col(i - 1) = points.col(ids[i]) - points.col(ids[0]);
    const auto gram = (edges.transpose() * edges).eval();
    auto factor = gram.llt();
    if (factor.info() != Eigen::Success) return false;
    Eigen::Matrix<double, N, 1> bary;
    bary.template tail<N - 1>() = factor.solve(edges.transpose() * (query - points.col(ids[0])));
    bary[0] = 1. - bary.template tail<N - 1>().sum();
    if (!bary.allFinite() || bary.minCoeff() < -1.e-12) return false;
    bary = bary.cwiseMax(0.);
    bary /= bary.sum();
    Eigen::Vector4d candidate = Eigen::Vector4d::Zero();
    for (int i = 0; i < N; ++i) candidate[ids[i]] = bary[i];
    const double squared = (points * candidate - query).squaredNorm();
    if (squared < distance) {
        distance = squared;
        weights = candidate;
    }
    return true;
}

void simplex_projection(const Tet6& points, const Vec6& query, double& distance, Eigen::Vector4d& weights) {
    if (simplex_candidate<4>(points, query, {0, 1, 2, 3}, distance, weights)) return;
    for (int i = 0; i < 4; ++i) {
        std::array<int, 3> face;
        for (int j = 0, k = 0; j < 4; ++j) if (i != j) face[k++] = j;
        simplex_candidate<3>(points, query, face, distance, weights);
    }
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            simplex_candidate<2>(points, query, {i, j}, distance, weights);
        }
        const double squared = (points.col(i) - query).squaredNorm();
        if (squared < distance) {
            distance = squared;
            weights = Eigen::Vector4d::Unit(i);
        }
    }
}

struct Bounds {
    Vec6 lo = Vec6::Constant(std::numeric_limits<double>::infinity());
    Vec6 hi = -lo;

    void include(const Bounds& other) {
        lo = lo.cwiseMin(other.lo);
        hi = hi.cwiseMax(other.hi);
    }

    double distance(const Vec6& query) const {
        return (lo - query).cwiseMax(query - hi).cwiseMax(0.).squaredNorm();
    }
};

struct Node {
    Bounds box;
    int first, end;
    int left = -1, right = -1;
};

class TetTree {
public:
    TetTree(const double* vertices, const std::int32_t* cells, int count)
        : vertices_(vertices), cells_(cells), boxes_(count), order_(count) {
        std::iota(order_.begin(), order_.end(), 0);
        for (int i = 0; i < count; ++i) {
            const Tet6 tet = corners(i);
            boxes_[i] = {tet.rowwise().minCoeff(), tet.rowwise().maxCoeff()};
        }
        nodes_.reserve(count / 3 + 1);
        build(0, count);
    }

    void project(const Vec6& query, std::int32_t& cell, Eigen::Vector4d& weights) const {
        double best = std::numeric_limits<double>::infinity();
        visit(0, query, best, cell, weights);
    }

private:
    Tet6 corners(int cell) const {
        Tet6 points;
        for (int k = 0; k < 4; ++k) {
            points.col(k) = Eigen::Map<const Vec6>(vertices_ + 6 * cells_[4 * cell + k]);
        }
        return points;
    }

    int build(int first, int end) {
        Node node{{}, first, end};
        for (int i = first; i < end; ++i) node.box.include(boxes_[order_[i]]);
        const int index = static_cast<int>(nodes_.size());
        nodes_.push_back(node);
        if (end - first <= 8) return index;
        Eigen::Index axis;
        (node.box.hi - node.box.lo).maxCoeff(&axis);
        const int mid = (first + end) / 2;
        std::nth_element(order_.begin() + first, order_.begin() + mid, order_.begin() + end,
                         [&](int a, int b) {
                             return boxes_[a].lo[axis] + boxes_[a].hi[axis]
                                  < boxes_[b].lo[axis] + boxes_[b].hi[axis];
                         });
        nodes_[index].left = build(first, mid);
        nodes_[index].right = build(mid, end);
        return index;
    }

    void visit(int index, const Vec6& query, double& best, std::int32_t& cell, Eigen::Vector4d& weights) const {
        const Node& node = nodes_[index];
        if (node.box.distance(query) >= best) return;
        if (node.left < 0) {
            for (int i = node.first; i < node.end; ++i) {
                const int candidate = order_[i];
                if (boxes_[candidate].distance(query) >= best) continue;
                const double previous = best;
                simplex_projection(corners(candidate), query, best, weights);
                if (best < previous) cell = candidate;
            }
            return;
        }
        int first = node.left, second = node.right;
        if (nodes_[second].box.distance(query) < nodes_[first].box.distance(query)) std::swap(first, second);
        visit(first, query, best, cell, weights);
        visit(second, query, best, cell, weights);
    }

    const double* vertices_;
    const std::int32_t* cells_;
    std::vector<Bounds> boxes_;
    std::vector<int> order_;
    std::vector<Node> nodes_;
};

extern "C" SVM_EXPORT void svm_project_tets(int count, const std::int32_t* cells, const double* vertices,
                                          int queries, const double* points, std::int32_t* ids, double* bary) {
    const TetTree tree(vertices, cells, count);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 128) num_threads(4)
#endif
    for (int i = 0; i < queries; ++i) {
        Eigen::Vector4d weights = Eigen::Vector4d::Zero();
        tree.project(Eigen::Map<const Vec6>(points + 6 * i), ids[i], weights);
        Eigen::Map<Eigen::Vector4d>(bary + 4 * i) = weights;
    }
}
