// 5.422 (T25): the kernel-level solver dependency graph. Pure orchestration --
// it holds no physics and touches no existing solve path.
#include "cf/coupling/SolverGraph.h"

#include "cf/common/Error.h"

#include <algorithm>
#include <queue>

namespace cf
{
namespace coupling
{

label SolverGraph::addNode(const std::string& name, std::function<void()> run,
                           std::function<scalar()> residual)
{
    if (!run) cfFatal("solverGraph: node '" + name + "' has no advance function");
    for (const GraphNode& n : nodes_)
        if (n.name == name)
            cfFatal("solverGraph: duplicate node name '" + name + "'");
    nodes_.push_back(GraphNode{name, std::move(run), std::move(residual)});
    dataAdj_.push_back({});
    inDegree_.push_back(0);
    built_ = false;
    return static_cast<label>(nodes_.size()) - 1;
}

void SolverGraph::addDependency(label from, label to)
{
    if (from < 0 || to < 0 || from >= nodeCount() || to >= nodeCount())
        cfFatal("solverGraph: dependency edge references an out-of-range node");
    if (from == to) cfFatal("solverGraph: node '" + name(from) + "' depends on itself");
    for (label t : dataAdj_[static_cast<std::size_t>(from)])
        if (t == to) return; // idempotent
    dataAdj_[static_cast<std::size_t>(from)].push_back(to);
    inDegree_[static_cast<std::size_t>(to)] += 1;
    built_ = false;
}

void SolverGraph::addCoupling(label from, label to)
{
    if (from < 0 || to < 0 || from >= nodeCount() || to >= nodeCount())
        cfFatal("solverGraph: coupling edge references an out-of-range node");
    couplingFrom_.push_back(from);
    couplingTo_.push_back(to);
    // A coupling edge is feedback; it deliberately does NOT enter the topological
    // in-degree, because the outer fixed-point (not the sweep order) closes it.
}

void SolverGraph::build()
{
    // Kahn's algorithm over the data edges; a stable queue (by node id) makes the
    // schedule deterministic across runs, which a checker can pin.
    std::vector<label> indeg = inDegree_;
    std::priority_queue<label, std::vector<label>, std::greater<label>> readyNodes;
    for (label i = 0; i < nodeCount(); ++i)
        if (indeg[static_cast<std::size_t>(i)] == 0) readyNodes.push(i);

    order_.clear();
    while (!readyNodes.empty())
    {
        const label n = readyNodes.top();
        readyNodes.pop();
        order_.push_back(n);
        for (const label m : dataAdj_[static_cast<std::size_t>(n)])
        {
            if (--indeg[static_cast<std::size_t>(m)] == 0) readyNodes.push(m);
        }
    }
    if (order_.size() != static_cast<std::size_t>(nodeCount()))
        cfFatal("solverGraph: the data dependencies contain a cycle; a coupling that"
                " must be iterated belongs on addCoupling, not addDependency");
    built_ = true;
}

SolverGraph::SolveReport SolverGraph::solve(scalar tolerance, label maxOuter)
{
    if (!built_) build();
    if (!(tolerance > 0)) cfFatal("solverGraph: the closure tolerance must be positive");
    if (maxOuter < 1) cfFatal("solverGraph: maxOuter must be at least 1");

    SolveReport rep;
    for (label sweep = 1; sweep <= maxOuter; ++sweep)
    {
        for (const label id : order_)
            nodes_[static_cast<std::size_t>(id)].run();

        scalar worst = 0;
        for (const label id : order_)
        {
            const GraphNode& n = nodes_[static_cast<std::size_t>(id)];
            if (!n.residual) continue;
            worst = std::max(worst, n.residual());
        }
        rep.sweeps = sweep;
        rep.worstResidual = worst;
        if (worst <= tolerance)
        {
            rep.converged = true;
            break;
        }
    }
    return rep;
}

} // namespace coupling
} // namespace cf
