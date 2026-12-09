#pragma once

#include <functional>
#include <string>
#include <vector>

#include "cf/common/Labels.h"

namespace cf
{
namespace coupling
{

/// 5.422 (T25): a kernel-level SOLVER DEPENDENCY GRAPH -- the orchestration the
/// hand-written 1D <-> 3D outer loops encoded implicitly and could not generalise.
///
/// The steady and transient coupling each hard-code ONE schedule: solve the 1D
/// network, ask every partner for its drop at the rate the network delivered,
/// refresh the coefficients, repeat. That is a two-layer graph with one feedback
/// set (the interface). A real System-Coupling assembly has many solvers with a
/// declared dependency structure -- region B's inflow needs region A's outlet,
/// a 0-D valve model feeds a 3D block which feeds the 1D network -- and the
/// executor must (a) run each node only after the nodes it depends on, (b) run
/// independent nodes in a stable order, and (c) close every CYCLIC dependency
/// (the coupling itself) by fixed-point iteration rather than pretending it is a
/// feed-forward edge.
///
/// This graph separates the two kinds of edge:
///   * a DATA dependency is a DAG edge: `to` runs after `from` within one sweep;
///   * a COUPLING edge is a declared feedback: it is NOT used to order the sweep,
///     it is the residual the outer fixed-point drives to zero.
/// A cycle made only of data dependencies is a real contradiction (A needs B and
/// B needs A within one sweep) and is refused; a cycle that goes through at least
/// one coupling edge is exactly what the interface iteration exists to solve.
///
/// Nodes are `std::function`s so the executor knows nothing about networks or
/// blocks -- they register themselves -- which is what lets a regression grade the
/// SCHEDULE (topological order + closure) independently of the physics.
struct GraphNode
{
    std::string name;
    /// advance the node by one sweep (reads its predecessors' outputs).
    std::function<void()> run;
    /// residual of the node's OWN coupling after a sweep; the outer loop stops
    /// when the worst node residual is below the tolerance. 0 for a pure
    /// feed-forward node (nothing to close).
    std::function<scalar()> residual = nullptr;
};

class SolverGraph
{
public:
    /// Add a node, returning its id. Names must be unique.
    label addNode(const std::string& name, std::function<void()> run,
                  std::function<scalar()> residual = nullptr);

    /// A strict data dependency: `to` runs after `from` in every sweep.
    void addDependency(label from, label to);

    /// A declared feedback (coupling) edge: excluded from the topological order,
    /// recorded so the sweep knows which residuals are the ones to close.
    void addCoupling(label from, label to);

    /// Compute the sweep order (Kahn's algorithm over the data edges, ties broken
    /// by insertion order so the schedule is deterministic). Fatal on a cycle
    /// purely among data dependencies. Idempotent; call once before `solve`.
    void build();

    /// Whether `build()` has produced a schedule.
    bool ready() const { return built_; }

    /// The deterministic sweep order, valid after `build()`.
    const std::vector<label>& order() const { return order_; }

    /// Run the fixed-point: repeatedly sweep the nodes in `order()`, asking each
    /// coupling node its residual, until the worst is below `tolerance` or
    /// `maxOuter` sweeps are spent. Returns the sweep count and the worst residual.
    /// A node whose residual is null contributes 0 (feed-forward: nothing to close).
    struct SolveReport
    {
        label sweeps = 0;
        scalar worstResidual = 0;
        bool converged = false;
    };
    SolveReport solve(scalar tolerance, label maxOuter);

    label nodeCount() const { return static_cast<label>(nodes_.size()); }
    const std::string& name(label id) const { return nodes_[static_cast<std::size_t>(id)].name; }

private:
    std::vector<GraphNode> nodes_;
    // adjacency of data edges only (from -> list of to) plus in-degrees.
    std::vector<std::vector<label>> dataAdj_;
    std::vector<label> inDegree_;
    std::vector<label> couplingFrom_, couplingTo_;
    std::vector<label> order_;
    bool built_ = false;
};

} // namespace coupling
} // namespace cf
