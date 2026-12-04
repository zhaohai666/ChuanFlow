// 5.270 (batch I3): the demo user correlation library. It exports the one
// C-ABI symbol the kernel dlsym()s and prices a declared holdup:
//   H_L = clamp(1.05 * lambda, lambda, 1)
// so the checker can pin the march against a known, non-shipped law and prove
// the plug-in path is wired end to end.
struct CfUserCorrelationIn {
    double rhoL, rhoG, muL, muG, sigma, vsl, vsg, pPa, diameter, roughness,
           lambda, sinTheta;
};

extern "C" double cfUserHoldup(const CfUserCorrelationIn* in) {
    double h = 1.05 * in->lambda;
    if (h < in->lambda) h = in->lambda;
    if (h > 1.0) h = 1.0;
    return h;
}
