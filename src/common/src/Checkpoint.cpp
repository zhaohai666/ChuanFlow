#include "cf/common/Checkpoint.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <sstream>

#include "cf/common/Error.h"

namespace cf
{
namespace
{

std::string formatDouble(double v, const std::string& where)
{
    if (!std::isfinite(v))
    {
        cfFatal("checkpoint: non-finite value in " + where);
    }
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

std::string trim(const std::string& s)
{
    std::size_t a = 0;
    while (a < s.size() && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r'))
        ++a;
    std::size_t b = s.size();
    while (b > a && (s[b - 1] == ' ' || s[b - 1] == '\t' || s[b - 1] == '\r'))
        --b;
    return s.substr(a, b - a);
}

double parseDoubleStrict(const std::string& text, const std::string& where)
{
    const std::string t = trim(text);
    if (t.empty()) cfFatal("checkpoint: empty number in " + where);
    std::istringstream is(t);
    double v = 0.0;
    is >> v;
    if (is.fail())
    {
        cfFatal("checkpoint: malformed number '" + t + "' in " + where);
    }
    if (!(is >> std::ws).eof())
    {
        cfFatal("checkpoint: trailing text after number in " + where);
    }
    if (!std::isfinite(v))
    {
        cfFatal("checkpoint: non-finite value in " + where);
    }
    return v;
}

void requireEol(std::istringstream& is, const std::string& where)
{
    if (!(is >> std::ws).eof())
    {
        cfFatal("checkpoint: trailing text on record line in " + where);
    }
}

} // namespace

void Checkpoint::setMeta(const std::string& key, const std::string& value)
{
    if (key.empty()) cfFatal("checkpoint: metadata key must not be empty");
    for (auto& [k, m] : meta_)
    {
        if (k == key)
        {
            m.kind = Meta::Kind::string;
            m.text = value;
            return;
        }
    }
    Meta m;
    m.kind = Meta::Kind::string;
    m.text = value;
    meta_.emplace_back(key, m);
}

void Checkpoint::setNumber(const std::string& key, double value)
{
    if (key.empty()) cfFatal("checkpoint: metadata key must not be empty");
    if (!std::isfinite(value))
        cfFatal("checkpoint: non-finite metadata number '" + key + "'");
    for (auto& [k, m] : meta_)
    {
        if (k == key)
        {
            m.kind = Meta::Kind::number;
            m.number = value;
            return;
        }
    }
    Meta m;
    m.kind = Meta::Kind::number;
    m.number = value;
    meta_.emplace_back(key, m);
}

void Checkpoint::setInteger(const std::string& key, long long value)
{
    if (key.empty()) cfFatal("checkpoint: metadata key must not be empty");
    for (auto& [k, m] : meta_)
    {
        if (k == key)
        {
            m.kind = Meta::Kind::integer;
            m.integer = value;
            return;
        }
    }
    Meta m;
    m.kind = Meta::Kind::integer;
    m.integer = value;
    meta_.emplace_back(key, m);
}

const Checkpoint::Meta* Checkpoint::findMeta(const std::string& key) const
{
    for (const auto& kv : meta_)
    {
        if (kv.first == key) return &kv.second;
    }
    return nullptr;
}

const Checkpoint::Array* Checkpoint::findArray(const std::string& name) const
{
    for (const auto& kv : arrays_)
    {
        if (kv.first == name) return &kv.second;
    }
    return nullptr;
}

bool Checkpoint::hasMeta(const std::string& key) const
{
    return findMeta(key) != nullptr;
}

bool Checkpoint::hasNumber(const std::string& key) const
{
    const Meta* m = findMeta(key);
    return m && m->kind == Meta::Kind::number;
}

bool Checkpoint::hasInteger(const std::string& key) const
{
    const Meta* m = findMeta(key);
    return m && m->kind == Meta::Kind::integer;
}

std::string Checkpoint::metaString(const std::string& key) const
{
    const Meta* m = findMeta(key);
    if (!m) cfFatal("checkpoint: missing metadata '" + key + "'");
    if (m->kind != Meta::Kind::string)
        cfFatal("checkpoint: metadata '" + key + "' is not a string");
    return m->text;
}

std::string Checkpoint::metaStringOr(const std::string& key,
                                     const std::string& fallback) const
{
    const Meta* m = findMeta(key);
    if (!m) return fallback;
    if (m->kind != Meta::Kind::string)
        cfFatal("checkpoint: metadata '" + key + "' is not a string");
    return m->text;
}

double Checkpoint::number(const std::string& key) const
{
    const Meta* m = findMeta(key);
    if (!m) cfFatal("checkpoint: missing metadata '" + key + "'");
    if (m->kind != Meta::Kind::number)
        cfFatal("checkpoint: metadata '" + key + "' is not a number");
    return m->number;
}

double Checkpoint::numberOr(const std::string& key, double fallback) const
{
    const Meta* m = findMeta(key);
    if (!m) return fallback;
    if (m->kind != Meta::Kind::number)
        cfFatal("checkpoint: metadata '" + key + "' is not a number");
    return m->number;
}

long long Checkpoint::integer(const std::string& key) const
{
    const Meta* m = findMeta(key);
    if (!m) cfFatal("checkpoint: missing metadata '" + key + "'");
    if (m->kind != Meta::Kind::integer)
        cfFatal("checkpoint: metadata '" + key + "' is not an integer");
    return m->integer;
}

long long Checkpoint::integerOr(const std::string& key,
                                long long fallback) const
{
    const Meta* m = findMeta(key);
    if (!m) return fallback;
    if (m->kind != Meta::Kind::integer)
        cfFatal("checkpoint: metadata '" + key + "' is not an integer");
    return m->integer;
}

void Checkpoint::addScalar(const std::string& name,
                           const std::vector<double>& values)
{
    if (name.empty()) cfFatal("checkpoint: array name must not be empty");
    if (findArray(name)) cfFatal("checkpoint: duplicate array '" + name + "'");
    Array a;
    a.kind = Kind::scalar;
    a.scalars.reserve(values.size());
    for (double v : values)
    {
        if (!std::isfinite(v))
            cfFatal("checkpoint: non-finite value in scalar array '" + name + "'");
        a.scalars.push_back(v);
    }
    arrays_.emplace_back(name, std::move(a));
}

void Checkpoint::addVector(const std::string& name,
                           const std::vector<Vector>& values)
{
    if (name.empty()) cfFatal("checkpoint: array name must not be empty");
    if (findArray(name)) cfFatal("checkpoint: duplicate array '" + name + "'");
    Array a;
    a.kind = Kind::vector;
    a.vectors.reserve(values.size());
    for (const Vector& v : values)
    {
        if (!std::isfinite(v.x) || !std::isfinite(v.y) || !std::isfinite(v.z))
            cfFatal("checkpoint: non-finite value in vector array '" + name + "'");
        a.vectors.push_back(v);
    }
    arrays_.emplace_back(name, std::move(a));
}

bool Checkpoint::hasArray(const std::string& name) const
{
    return findArray(name) != nullptr;
}

std::vector<double> Checkpoint::scalarArray(const std::string& name) const
{
    const Array* a = findArray(name);
    if (!a) cfFatal("checkpoint: missing scalar array '" + name + "'");
    if (a->kind != Kind::scalar)
        cfFatal("checkpoint: array '" + name + "' is not scalar");
    return a->scalars;
}

std::vector<Vector> Checkpoint::vectorArray(const std::string& name) const
{
    const Array* a = findArray(name);
    if (!a) cfFatal("checkpoint: missing vector array '" + name + "'");
    if (a->kind != Kind::vector)
        cfFatal("checkpoint: array '" + name + "' is not a vector array");
    return a->vectors;
}

void Checkpoint::write(const std::string& path) const
{
    if (path.empty()) cfFatal("checkpoint: output path must not be empty");
    const std::string tmp = path + ".tmp";
    {
        std::ofstream out(tmp, std::ios::binary);
        if (!out)
            cfFatal("checkpoint: cannot open '" + tmp + "' for writing");
        out << "CFCHECKPOINT " << formatVersion << '\n';
        for (const auto& [key, m] : meta_)
        {
            if (m.kind == Meta::Kind::string)
            {
                out << "meta " << key << ' ' << std::quoted(m.text) << '\n';
            }
            else if (m.kind == Meta::Kind::number)
            {
                out << "number " << key << ' '
                    << formatDouble(m.number, "metadata '" + key + "'") << '\n';
            }
            else
            {
                out << "integer " << key << ' ' << m.integer << '\n';
            }
        }
        for (const auto& [name, a] : arrays_)
        {
            if (a.kind == Kind::scalar)
            {
                out << "scalar " << name << ' ' << a.scalars.size() << '\n';
                for (double v : a.scalars)
                {
                    out << formatDouble(v, "scalar array '" + name + "'") << '\n';
                }
            }
            else
            {
                out << "vector " << name << ' ' << a.vectors.size() << '\n';
                for (const Vector& v : a.vectors)
                {
                    out << formatDouble(v.x, "vector array '" + name + "'") << ' '
                        << formatDouble(v.y, "vector array '" + name + "'") << ' '
                        << formatDouble(v.z, "vector array '" + name + "'") << '\n';
                }
            }
        }
        out << "end\n";
        if (!out)
        {
            out.close();
            std::remove(tmp.c_str());
            cfFatal("checkpoint: write failed for '" + path + "'");
        }
    }
    if (std::rename(tmp.c_str(), path.c_str()) != 0)
    {
        std::remove(tmp.c_str());
        cfFatal("checkpoint: cannot rename '" + tmp + "' to '" + path + "'");
    }
}

Checkpoint Checkpoint::read(const std::string& path)
{
    std::ifstream in(path, std::ios::binary);
    if (!in) cfFatal("checkpoint: cannot open '" + path + "' for reading");

    Checkpoint cp;
    std::string line;
    if (!std::getline(in, line))
        cfFatal("checkpoint: empty checkpoint file '" + path + "'");
    if (trim(line) != "CFCHECKPOINT 1")
    {
        cfFatal("checkpoint: '" + path + "' is not a version-1 checkpoint"
                " (bad header)");
    }

    auto readScalarValues = [&](std::size_t n, const std::string& name) {
        std::vector<double> values;
        values.reserve(n);
        while (values.size() < n)
        {
            if (!std::getline(in, line))
                cfFatal("checkpoint: truncated scalar array '" + name
                        + "' in '" + path + "'");
            const std::string t = trim(line);
            if (t.empty()) continue;
            values.push_back(parseDoubleStrict(t, "scalar array '" + name
                                                   + "' in '" + path + "'"));
        }
        return values;
    };
    auto readVectorValues = [&](std::size_t n, const std::string& name) {
        std::vector<Vector> values;
        values.reserve(n);
        while (values.size() < n)
        {
            if (!std::getline(in, line))
                cfFatal("checkpoint: truncated vector array '" + name
                        + "' in '" + path + "'");
            const std::string t = trim(line);
            if (t.empty()) continue;
            std::istringstream vs(t);
            std::string a, b, c;
            if (!(vs >> a >> b >> c) || !(vs >> std::ws).eof())
                cfFatal("checkpoint: malformed vector in array '" + name
                        + "' in '" + path + "'");
            values.push_back(Vector{
                parseDoubleStrict(a, "vector array '" + name + "' in '" + path + "'"),
                parseDoubleStrict(b, "vector array '" + name + "' in '" + path + "'"),
                parseDoubleStrict(c, "vector array '" + name + "' in '" + path + "'")});
        }
        return values;
    };

    bool sawEnd = false;
    while (std::getline(in, line))
    {
        const std::string t = trim(line);
        if (t.empty()) continue;
        std::istringstream is(t);
        std::string tag;
        is >> tag;
        const std::string where = "record '" + tag + "' in '" + path + "'";
        if (tag == "end")
        {
            requireEol(is, where);
            sawEnd = true;
            break;
        }
        else if (tag == "meta")
        {
            std::string key;
            std::string value;
            if (!(is >> key)) cfFatal("checkpoint: malformed meta line in '" + path + "'");
            if (!(is >> std::quoted(value)))
                cfFatal("checkpoint: malformed quoted string for meta '" + key
                        + "' in '" + path + "'");
            requireEol(is, where);
            if (key.empty()) cfFatal("checkpoint: empty metadata key in '" + path + "'");
            if (cp.hasMeta(key))
                cfFatal("checkpoint: duplicate metadata '" + key + "' in '" + path + "'");
            cp.meta_.emplace_back(key, Meta{Meta::Kind::string, value, 0.0, 0});
        }
        else if (tag == "number")
        {
            std::string key, tok;
            if (!(is >> key >> tok)) cfFatal("checkpoint: malformed number line in '" + path + "'");
            requireEol(is, where);
            if (key.empty()) cfFatal("checkpoint: empty metadata key in '" + path + "'");
            if (cp.hasMeta(key))
                cfFatal("checkpoint: duplicate metadata '" + key + "' in '" + path + "'");
            const double v = parseDoubleStrict(tok, "metadata '" + key
                                                    + "' in '" + path + "'");
            cp.meta_.emplace_back(key, Meta{Meta::Kind::number, "", v, 0});
        }
        else if (tag == "integer")
        {
            std::string key;
            long long v = 0;
            if (!(is >> key >> v)) cfFatal("checkpoint: malformed integer line in '" + path + "'");
            requireEol(is, where);
            if (key.empty()) cfFatal("checkpoint: empty metadata key in '" + path + "'");
            if (cp.hasMeta(key))
                cfFatal("checkpoint: duplicate metadata '" + key + "' in '" + path + "'");
            cp.meta_.emplace_back(key, Meta{Meta::Kind::integer, "", 0.0, v});
        }
        else if (tag == "scalar")
        {
            std::string name;
            long long n = -1;
            if (!(is >> name >> n) || n < 0)
                cfFatal("checkpoint: malformed scalar header in '" + path + "'");
            requireEol(is, where);
            if (name.empty()) cfFatal("checkpoint: empty array name in '" + path + "'");
            if (cp.findArray(name))
                cfFatal("checkpoint: duplicate array '" + name + "' in '" + path + "'");
            Array a;
            a.kind = Kind::scalar;
            a.scalars = readScalarValues(static_cast<std::size_t>(n), name);
            cp.arrays_.emplace_back(name, std::move(a));
        }
        else if (tag == "vector")
        {
            std::string name;
            long long n = -1;
            if (!(is >> name >> n) || n < 0)
                cfFatal("checkpoint: malformed vector header in '" + path + "'");
            requireEol(is, where);
            if (name.empty()) cfFatal("checkpoint: empty array name in '" + path + "'");
            if (cp.findArray(name))
                cfFatal("checkpoint: duplicate array '" + name + "' in '" + path + "'");
            Array a;
            a.kind = Kind::vector;
            a.vectors = readVectorValues(static_cast<std::size_t>(n), name);
            cp.arrays_.emplace_back(name, std::move(a));
        }
        else
        {
            cfFatal("checkpoint: unknown record '" + tag + "' in '" + path + "'");
        }
    }
    if (!sawEnd)
        cfFatal("checkpoint: '" + path + "' is truncated (missing end)");
    return cp;
}

} // namespace cf
