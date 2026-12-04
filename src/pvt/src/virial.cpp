#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/Virial.h"

namespace cf::pvt
{

VirialComponent virialCoefficient(const Component& c, scalar T, scalar B2)
{
    if (!(T > 0.0)) cfFatal("pvt: virial temperature must be positive");
    if (!(c.Tc > 0.0) || !(c.Pc > 0.0))
        cfFatal("pvt: virial component needs positive Tc and Pc");
    if (!std::isfinite(B2)) cfFatal("pvt: virial B2 must be finite");

    const scalar Tr = T / c.Tc;
    VirialComponent out;
    out.B0 = 0.083 - 0.422 / std::pow(Tr, 1.6);
    out.B1 = 0.139 - 0.172 / std::pow(Tr, 4.2);
    out.B2 = B2;
    out.B = kGasConstant * c.Tc / c.Pc * (out.B0 + c.acentric * out.B1 + out.B2);
    out.Bp = out.B / (kGasConstant * T);
    return out;
}

VirialState virialState(const Mixture& mix, scalar T, scalar p, scalar Cmix)
{
    if (!(T > 0.0)) cfFatal("pvt: virial temperature must be positive");
    if (!(p > 0.0)) cfFatal("pvt: virial pressure must be positive");
    if (!std::isfinite(Cmix)) cfFatal("pvt: virial C must be finite");

    const auto& comps = mix.components();
    const auto& x = mix.fractions();
    VirialState st;
    for (std::size_t i = 0; i < comps.size(); ++i)
    {
        st.perComponent.push_back(virialCoefficient(comps[i], T));
        st.Bmix += x[i] * st.perComponent[i].B;
    }
    const scalar RT = kGasConstant * T;
    // Truncated pressure series Z = 1 + (B/RT) p + ((C - B^2)/RT^2) p^2.
    st.Z = 1.0 + st.Bmix / RT * p + (Cmix - st.Bmix * st.Bmix) / (RT * RT) * p * p;
    st.v = st.Z * RT / p;
    st.rho = mix.molarMass() / st.v;
    return st;
}

} // namespace cf::pvt
