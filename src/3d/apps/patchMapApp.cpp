// chflow-3d-patch-map (5.590 PATCHMAP): exact area-overlap mapping between two
// planar non-conformal patches (translation/rotation/refinement allowed).
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/PatchMapping.h"

using namespace cf;

namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

std::vector<scalar> readVec3(const Dictionary& d, const std::string& role,
                             const std::string& key)
{
    if (!d.has(key)) cfFatal("patchMap " + role + ": needs " + key);
    const auto l = d.getScalarList(key);
    if (l.size() != 3)
        cfFatal("patchMap " + role + ": " + key + " needs three components");
    return {l[0], l[1], l[2]};
}

PatchSpec readPatch(const Dictionary& d, const std::string& role)
{
    for (const auto& key : d.keys())
        if (key != "origin" && key != "u" && key != "v" && key != "nu"
            && key != "nv" && key != "values")
            cfFatal("patchMap " + role + ": unknown key '" + key + "'");
    PatchSpec s;
    const auto o = readVec3(d, role, "origin");
    const auto u = readVec3(d, role, "u");
    const auto v = readVec3(d, role, "v");
    s.origin = Vector{o[0], o[1], o[2]};
    s.u = Vector{u[0], u[1], u[2]};
    s.v = Vector{v[0], v[1], v[2]};
    if (!d.has("nu")) cfFatal("patchMap " + role + ": needs nu");
    if (!d.has("nv")) cfFatal("patchMap " + role + ": needs nv");
    const scalar nuf = d.getScalar("nu");
    const scalar nvf = d.getScalar("nv");
    if (!std::isfinite(nuf) || nuf != std::floor(nuf) || nuf < 1
        || nuf > 1e6)
        cfFatal("patchMap " + role + ": nu must be a positive integer");
    if (!std::isfinite(nvf) || nvf != std::floor(nvf) || nvf < 1
        || nvf > 1e6)
        cfFatal("patchMap " + role + ": nv must be a positive integer");
    s.nu = static_cast<int>(nuf);
    s.nv = static_cast<int>(nvf);
    if (d.has("values"))
    {
        const auto vv = d.getScalarList("values");
        if (static_cast<int>(vv.size()) != s.nu * s.nv)
            cfFatal("patchMap " + role + ": values needs nu*nv entries");
        s.values.assign(vv.begin(), vv.end());
    }
    s.validate(role);
    return s;
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-patch-map <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("patchMap"))
            cfFatal("patchMapApp: needs a patchMap{} declaration");
        const Dictionary& pm = caseDict.getDict("patchMap");
        for (const auto& key : pm.keys())
            if (key != "donor" && key != "receiver")
                cfFatal("patchMap: unknown key '" + key + "'");
        if (!pm.has("donor") || !pm.has("receiver"))
            cfFatal("patchMap: needs donor{} and receiver{}");
        const PatchSpec donor = readPatch(pm.getDict("donor"), "donor");
        const PatchSpec receiver = readPatch(pm.getDict("receiver"), "receiver");
        if (donor.values.empty() && receiver.values.empty())
            cfFatal("patchMap: needs donor values or receiver values");

        const PatchMappingResult map = buildPatchMapping(donor, receiver);
        const std::vector<scalar> recvVals = mapDonorToReceiver(map, donor, receiver);
        const std::vector<scalar> backVals = mapReceiverToDonor(map, donor, receiver);

        log::info("patchMap: donorFaces ", donor.faceCount(), " receiverFaces ",
                  receiver.faceCount(), " donorArea ", num(donor.area()),
                  " receiverArea ", num(receiver.area()), " overlapArea ",
                  num(map.overlapAreaTotal), " donorCoverage ",
                  num(map.donorCoverageTotal), " receiverCoverage ",
                  num(map.receiverCoverageTotal));
        const scalar aD = donor.faceArea();
        const scalar aR = receiver.faceArea();
        const int nD = donor.faceCount();
        const int nR = receiver.faceCount();
        scalar maxErr = 0;
        for (int j = 0; j < nR; ++j)
        {
            scalar sum = 0;
            for (int i = 0; i < nD; ++i)
                sum += map.toReceiver[static_cast<std::size_t>(j * nD + i)];
            maxErr = std::max(maxErr, std::abs(sum - map.receiverCoverage[static_cast<std::size_t>(j)]));
            if (!recvVals.empty())
                log::info("patchMap receiver ", j, ": area ", num(aR), " coverage ",
                          num(map.receiverCoverage[static_cast<std::size_t>(j)]),
                          " value ", num(recvVals[static_cast<std::size_t>(j)]));
            else
                log::info("patchMap receiver ", j, ": area ", num(aR), " coverage ",
                          num(map.receiverCoverage[static_cast<std::size_t>(j)]));
        }
        for (int i = 0; i < nD; ++i)
        {
            scalar sum = 0;
            for (int j = 0; j < nR; ++j)
                sum += map.toDonor[static_cast<std::size_t>(j * nD + i)];
            maxErr = std::max(maxErr, std::abs(sum - map.donorCoverage[static_cast<std::size_t>(i)]));
            if (!backVals.empty())
                log::info("patchMap donor ", i, ": area ", num(aD), " coverage ",
                          num(map.donorCoverage[static_cast<std::size_t>(i)]),
                          " value ", num(backVals[static_cast<std::size_t>(i)]));
            else
                log::info("patchMap donor ", i, ": area ", num(aD), " coverage ",
                          num(map.donorCoverage[static_cast<std::size_t>(i)]));
        }
        scalar donorIntegral = 0, receiverIntegral = 0, overlapIntegral = 0;
        if (!donor.values.empty())
        {
            for (int i = 0; i < nD; ++i)
                donorIntegral += aD * donor.values[static_cast<std::size_t>(i)];
            for (int j = 0; j < nR; ++j)
                receiverIntegral += aR * recvVals[static_cast<std::size_t>(j)];
            for (int j = 0; j < nR; ++j)
                for (int i = 0; i < nD; ++i)
                    overlapIntegral += map.overlapArea[static_cast<std::size_t>(j * nD + i)]
                                       * donor.values[static_cast<std::size_t>(i)];
        }
        scalar receiverInput = 0, reverseIntegral = 0;
        if (!receiver.values.empty())
        {
            for (int j = 0; j < nR; ++j)
                receiverInput += aR * receiver.values[static_cast<std::size_t>(j)];
            for (int i = 0; i < nD; ++i)
                reverseIntegral += aD * backVals[static_cast<std::size_t>(i)];
        }
        log::info("patchMap summary: donorIntegral ", num(donorIntegral),
                  " receiverIntegral ", num(receiverIntegral),
                  " donorBalance ", num(receiverIntegral - donorIntegral),
                  " overlapIntegral ", num(overlapIntegral),
                  " donorUncovered ", num(donorIntegral - overlapIntegral),
                  " receiverInput ", num(receiverInput),
                  " reverseIntegral ", num(reverseIntegral),
                  " receiverBalance ", num(reverseIntegral - receiverInput),
                  " maxWeightErr ", num(maxErr));
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error("patchMapApp: ", e.what());
        return 1;
    }
}
