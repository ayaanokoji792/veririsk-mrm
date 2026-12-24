// A small strict JSON reader, so that the engine depends on nothing but the standard library.
// Strict means: duplicate keys, trailing text, NaN, comments and unknown fields are all errors.
#pragma once

#include <cstdint>
#include <initializer_list>
#include <memory>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace veririsk {

class Json {
public:
    using Array = std::vector<Json>;
    using Object = std::vector<std::pair<std::string, Json>>;

    /// `name` appears in error messages. Throws InputError.
    static Json parse(std::string_view text, const std::string& name);

    [[nodiscard]] double number() const;
    [[nodiscard]] std::int64_t integer() const;
    [[nodiscard]] const std::string& string() const;
    [[nodiscard]] const Array& array() const;
    [[nodiscard]] const Array& array(std::size_t size) const;
    [[nodiscard]] const Object& object() const;
    /// Member by name; throws if it is missing.
    [[nodiscard]] const Json& operator[](std::string_view key) const;
    /// Throws unless the object has exactly these members.
    const Json& only(std::initializer_list<std::string_view> keys) const;
    [[nodiscard]] const std::string& where() const { return *where_; }

private:
    friend class JsonParser;
    [[noreturn]] void fail(const std::string& what) const;
    std::variant<std::nullptr_t, bool, double, std::string, Array, Object> v_ = nullptr;
    std::shared_ptr<const std::string> where_ = std::make_shared<std::string>("$");
};

}  // namespace veririsk
