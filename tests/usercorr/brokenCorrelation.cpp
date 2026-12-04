// 5.270 (batch I3): a library that does NOT export cfUserHoldup, used to
// prove the kernel refuses a plug-in with the wrong signature at parse time.
extern "C" double notTheSymbol(int x) { return static_cast<double>(x); }
