#pragma once

#include <string>
#include <utility>
#include <vector>

#include "cf/common/Field.h"
#include "cf/common/Vector.h"

namespace cf
{

/// Self-describing transient checkpoint shared by the 3D and 1D apps.
///
/// The on-disk form is a plain-text, round-trip-exact snapshot:
///
///   CFCHECKPOINT 1
///   meta    casePath "some path/case.dict"
///   number  time 0.5
///   integer step 10
///   scalar  alphaG 8
///   <8 values, full double precision>
///   vector  UG 8
///   <8 "x y z" triples>
///   end
///
/// Doubles are printed with 17 significant digits (max_digits10), so a value
/// written and read back is bit-for-bit the same double. Non-finite values
/// are refused on both sides: a checkpoint that cannot be restored exactly is
/// not written in the first place.
///
/// The writer stages through "<path>.tmp" and renames it into place, so an
/// interrupted write cannot leave a truncated checkpoint behind.
class Checkpoint
{
public:
    static constexpr int formatVersion = 1;

    // ---- metadata ----
    void setMeta(const std::string& key, const std::string& value);
    void setNumber(const std::string& key, double value);
    void setInteger(const std::string& key, long long value);

    bool hasMeta(const std::string& key) const;
    bool hasNumber(const std::string& key) const;
    bool hasInteger(const std::string& key) const;
    std::string metaString(const std::string& key) const;
    std::string metaStringOr(const std::string& key,
                             const std::string& fallback) const;
    double number(const std::string& key) const;
    double numberOr(const std::string& key, double fallback) const;
    long long integer(const std::string& key) const;
    long long integerOr(const std::string& key, long long fallback) const;

    // ---- named arrays ----
    void addScalar(const std::string& name, const std::vector<double>& values);
    void addVector(const std::string& name, const std::vector<Vector>& values);
    bool hasArray(const std::string& name) const;
    std::vector<double> scalarArray(const std::string& name) const;
    std::vector<Vector> vectorArray(const std::string& name) const;

    // ---- file I/O ----
    void write(const std::string& path) const;
    static Checkpoint read(const std::string& path);

private:
    enum class Kind { scalar, vector };
    struct Array
    {
        Kind kind = Kind::scalar;
        std::vector<double> scalars;
        std::vector<Vector> vectors;
        std::size_t size() const
        {
            return kind == Kind::scalar ? scalars.size() : vectors.size();
        }
    };
    struct Meta
    {
        enum class Kind { string, number, integer } kind = Kind::string;
        std::string text;
        double number = 0.0;
        long long integer = 0;
    };

    std::vector<std::pair<std::string, Meta>> meta_;
    std::vector<std::pair<std::string, Array>> arrays_;

    const Meta* findMeta(const std::string& key) const;
    const Array* findArray(const std::string& name) const;
};

} // namespace cf
