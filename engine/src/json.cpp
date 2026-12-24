#include "veririsk/json.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>

#include "veririsk/types.hpp"

namespace veririsk {

class JsonParser {
public:
    JsonParser(std::string_view s, const std::string& name) : s_(s), name_(name) {}
    Json run() {
        Json v = value(name_, 0);
        space();
        if (i_ != s_.size()) fail("text after the end of the document");
        return v;
    }

private:
    [[noreturn]] void fail(const std::string& what) const {
        const auto line = 1 + std::count(s_.begin(), s_.begin() + static_cast<std::ptrdiff_t>(std::min(i_, s_.size())), '\n');
        throw InputError(name_ + ":" + std::to_string(line) + ": " + what);
    }
    void space() {
        while (i_ < s_.size() && (s_[i_] == ' ' || s_[i_] == '\n' || s_[i_] == '\t' || s_[i_] == '\r')) ++i_;
    }
    char peek() {
        space();
        if (i_ >= s_.size()) fail("unexpected end of text");
        return s_[i_];
    }
    void expect(char c) {
        if (peek() != c) fail(std::string("expected '") + c + "'");
        ++i_;
    }
    bool word(std::string_view w) {
        if (s_.substr(i_, w.size()) != w) return false;
        i_ += w.size();
        return true;
    }
    static void utf8(std::string& out, unsigned c) {
        if (c < 0x80) {
            out += static_cast<char>(c);
        } else if (c < 0x800) {
            out += static_cast<char>(0xC0 | (c >> 6));
            out += static_cast<char>(0x80 | (c & 0x3F));
        } else {
            out += static_cast<char>(0xE0 | (c >> 12));
            out += static_cast<char>(0x80 | ((c >> 6) & 0x3F));
            out += static_cast<char>(0x80 | (c & 0x3F));
        }
    }
    std::string string() {
        expect('"');
        std::string out;
        for (;;) {
            if (i_ >= s_.size()) fail("unterminated string");
            const char c = s_[i_++];
            if (c == '"') return out;
            if (static_cast<unsigned char>(c) < 0x20) fail("control character in a string");
            if (c != '\\') {
                out += c;
                continue;
            }
            if (i_ >= s_.size()) fail("unterminated string");
            switch (s_[i_++]) {
                case '"': out += '"'; break;
                case '\\': out += '\\'; break;
                case '/': out += '/'; break;
                case 'b': out += '\b'; break;
                case 'f': out += '\f'; break;
                case 'n': out += '\n'; break;
                case 'r': out += '\r'; break;
                case 't': out += '\t'; break;
                case 'u': {
                    unsigned c4 = 0;
                    if (i_ + 4 > s_.size()) fail("bad \\u escape");
                    const auto r = std::from_chars(s_.data() + i_, s_.data() + i_ + 4, c4, 16);
                    if (r.ptr != s_.data() + i_ + 4) fail("bad \\u escape");
                    if (c4 >= 0xD800 && c4 < 0xE000) fail("surrogate escapes are not supported");
                    utf8(out, c4);
                    i_ += 4;
                    break;
                }
                default: fail("bad escape");
            }
        }
    }
    double number() {
        // from_chars accepts more than JSON does ("01", ".5", "inf"), so check the shape first.
        std::size_t j = i_;
        const auto digit = [&] { return j < s_.size() && s_[j] >= '0' && s_[j] <= '9'; };
        const auto digits = [&] {
            if (!digit()) fail("bad number");
            while (digit()) ++j;
        };
        if (j < s_.size() && s_[j] == '-') ++j;
        if (j < s_.size() && s_[j] == '0') {
            ++j;
            if (digit()) fail("bad number");
        } else {
            digits();
        }
        if (j < s_.size() && s_[j] == '.') {
            ++j;
            digits();
        }
        if (j < s_.size() && (s_[j] == 'e' || s_[j] == 'E')) {
            ++j;
            if (j < s_.size() && (s_[j] == '+' || s_[j] == '-')) ++j;
            digits();
        }
        double x = 0;
        const auto r = std::from_chars(s_.data() + i_, s_.data() + j, x);
        if (r.ec != std::errc() || !std::isfinite(x)) fail("number out of range");
        i_ = j;
        return x;
    }
    Json value(const std::string& where, int depth) {
        if (depth > 64) fail("nested too deeply");
        Json out;
        out.where_ = std::make_shared<std::string>(where);
        const char c = peek();
        if (c == '{') {
            ++i_;
            Json::Object o;
            if (peek() == '}') {
                ++i_;
            } else {
                for (;;) {
                    (void)peek();
                    std::string key = string();
                    for (const auto& kv : o)
                        if (kv.first == key) fail("duplicate field '" + key + "'");
                    expect(':');
                    Json v = value(where + "." + key, depth + 1);
                    o.emplace_back(std::move(key), std::move(v));
                    if (peek() == '}') {
                        ++i_;
                        break;
                    }
                    expect(',');
                }
            }
            out.v_ = std::move(o);
        } else if (c == '[') {
            ++i_;
            Json::Array a;
            if (peek() == ']') {
                ++i_;
            } else {
                for (;;) {
                    a.push_back(value(where + "[" + std::to_string(a.size()) + "]", depth + 1));
                    if (peek() == ']') {
                        ++i_;
                        break;
                    }
                    expect(',');
                }
            }
            out.v_ = std::move(a);
        } else if (c == '"') {
            out.v_ = string();
        } else if (word("true")) {
            out.v_ = true;
        } else if (word("false")) {
            out.v_ = false;
        } else if (word("null")) {
            out.v_ = nullptr;
        } else {
            out.v_ = number();
        }
        return out;
    }

    std::string_view s_;
    const std::string& name_;
    std::size_t i_ = 0;
};

Json Json::parse(std::string_view text, const std::string& name) { return JsonParser(text, name).run(); }

void Json::fail(const std::string& what) const { throw InputError(*where_ + ": " + what); }

double Json::number() const {
    if (const auto* p = std::get_if<double>(&v_)) return *p;
    fail("expected a number");
}
std::int64_t Json::integer() const {
    const double x = number();
    if (x != std::floor(x) || std::abs(x) > 9007199254740991.0) fail("expected an integer");
    return static_cast<std::int64_t>(x);
}
const std::string& Json::string() const {
    if (const auto* p = std::get_if<std::string>(&v_)) return *p;
    fail("expected a string");
}
const Json::Array& Json::array() const {
    if (const auto* p = std::get_if<Array>(&v_)) return *p;
    fail("expected an array");
}
const Json::Array& Json::array(std::size_t size) const {
    const Array& a = array();
    if (a.size() != size) fail("expected " + std::to_string(size) + " elements");
    return a;
}
const Json::Object& Json::object() const {
    if (const auto* p = std::get_if<Object>(&v_)) return *p;
    fail("expected an object");
}
const Json& Json::operator[](std::string_view key) const {
    for (const auto& kv : object())
        if (kv.first == key) return kv.second;
    fail("missing field '" + std::string(key) + "'");
}
const Json& Json::only(std::initializer_list<std::string_view> keys) const {
    for (const auto& kv : object())
        if (std::find(keys.begin(), keys.end(), kv.first) == keys.end())
            fail("unknown field '" + kv.first + "'");
    for (const auto k : keys) (void)(*this)[k];
    return *this;
}

}  // namespace veririsk
