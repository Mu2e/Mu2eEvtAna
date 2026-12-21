//
// Minimal JSON reader/writer used by the selection configuration (SelectionConfig).
// Self-contained so the package has no external JSON dependency. Objects keep their key order.
// Supports the full JSON syntax (numbers are doubles); "//" and "/* */" comments are accepted as an extension.
//
#ifndef MU2EEVTANA_MINIJSON_HH
#define MU2EEVTANA_MINIJSON_HH

#include <string>
#include <vector>
#include <stdexcept>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace Mu2eEvtAna {
  namespace minijson {

    struct Value {
      enum Type { kNull, kBool, kNumber, kString, kArray, kObject };
      Type                     type = kNull;
      bool                     b    = false;
      double                   num  = 0.;
      std::string              str;
      std::vector<Value>       arr;   // array elements
      std::vector<std::string> keys;  // object keys, in file order
      std::vector<Value>       vals;  // object values, parallel to keys
      int                      line = 0; // source line of the value (for error messages)

      bool IsNull()   const { return type == kNull;   }
      bool IsBool()   const { return type == kBool;   }
      bool IsNumber() const { return type == kNumber; }
      bool IsString() const { return type == kString; }
      bool IsArray()  const { return type == kArray;  }
      bool IsObject() const { return type == kObject; }

      const Value* Find(const std::string& key) const {
        for(size_t i = 0; i < keys.size(); ++i) if(keys[i] == key) return &vals[i];
        return nullptr;
      }
      static const char* TypeName(Type t) {
        switch(t) {
        case kNull: return "null"; case kBool: return "boolean"; case kNumber: return "number";
        case kString: return "string"; case kArray: return "array"; default: return "object";
        }
      }
    };

    inline std::string Quote(const std::string& s) {
      std::string out = "\"";
      for(const char c : s) {
        switch(c) {
        case '"' : out += "\\\""; break;
        case '\\': out += "\\\\"; break;
        case '\n': out += "\\n" ; break;
        case '\t': out += "\\t" ; break;
        case '\r': out += "\\r" ; break;
        default:
          if(static_cast<unsigned char>(c) < 0x20) { char buf[8]; snprintf(buf, sizeof(buf), "\\u%04x", c); out += buf; }
          else out += c;
        }
      }
      return out + "\"";
    }

    inline std::string NumberToString(double x) {
      char buf[40];
      if(std::floor(x) == x && std::fabs(x) < 1e15) snprintf(buf, sizeof(buf), "%.0f", x);
      else                                          snprintf(buf, sizeof(buf), "%.17g", x);
      return buf;
    }

    // Compact serialization
    inline std::string Dump(const Value& v) {
      switch(v.type) {
      case Value::kNull  : return "null";
      case Value::kBool  : return v.b ? "true" : "false";
      case Value::kNumber: return NumberToString(v.num);
      case Value::kString: return Quote(v.str);
      case Value::kArray : {
        std::string out = "[";
        for(size_t i = 0; i < v.arr.size(); ++i) out += (i ? "," : "") + Dump(v.arr[i]);
        return out + "]";
      }
      default: {
        std::string out = "{";
        for(size_t i = 0; i < v.keys.size(); ++i) out += (i ? "," : "") + Quote(v.keys[i]) + ":" + Dump(v.vals[i]);
        return out + "}";
      }
      }
    }

    class Parser {
    public:
      explicit Parser(const std::string& text) : s_(text) {}
      Value ParseDocument() {
        Value v = ParseValue(0);
        SkipWs();
        if(pos_ != s_.size()) Fail("unexpected text after the JSON document");
        return v;
      }
    private:
      const std::string& s_;
      size_t pos_  = 0;
      int    line_ = 1;

      [[noreturn]] void Fail(const std::string& msg) const {
        throw std::runtime_error("JSON syntax error at line " + std::to_string(line_) + ": " + msg);
      }
      void SkipWs() {
        while(pos_ < s_.size()) {
          const char c = s_[pos_];
          if(c == '\n') { ++line_; ++pos_; }
          else if(c == ' ' || c == '\t' || c == '\r') ++pos_;
          else if(c == '/' && pos_ + 1 < s_.size() && s_[pos_+1] == '/') { while(pos_ < s_.size() && s_[pos_] != '\n') ++pos_; }
          else if(c == '/' && pos_ + 1 < s_.size() && s_[pos_+1] == '*') {
            pos_ += 2;
            while(pos_ + 1 < s_.size() && !(s_[pos_] == '*' && s_[pos_+1] == '/')) { if(s_[pos_] == '\n') ++line_; ++pos_; }
            if(pos_ + 1 >= s_.size()) Fail("unterminated comment");
            pos_ += 2;
          } else break;
        }
      }
      bool Match(const char* word) {
        const size_t n = std::char_traits<char>::length(word);
        if(s_.compare(pos_, n, word) == 0) { pos_ += n; return true; }
        return false;
      }
      std::string ParseString() {
        ++pos_; // opening quote
        std::string out;
        while(true) {
          if(pos_ >= s_.size()) Fail("unterminated string");
          const char c = s_[pos_++];
          if(c == '"') break;
          if(c == '\n') Fail("newline inside a string");
          if(c != '\\') { out += c; continue; }
          if(pos_ >= s_.size()) Fail("unterminated string");
          const char e = s_[pos_++];
          switch(e) {
          case '"': out += '"'; break;  case '\\': out += '\\'; break; case '/': out += '/'; break;
          case 'b': out += '\b'; break; case 'f': out += '\f'; break;  case 'n': out += '\n'; break;
          case 'r': out += '\r'; break; case 't': out += '\t'; break;
          case 'u': {
            if(pos_ + 4 > s_.size()) Fail("bad \\u escape");
            const unsigned code = std::strtoul(s_.substr(pos_, 4).c_str(), nullptr, 16);
            pos_ += 4;
            if(code < 0x80) out += static_cast<char>(code);
            else if(code < 0x800) { out += static_cast<char>(0xC0 | (code >> 6)); out += static_cast<char>(0x80 | (code & 0x3F)); }
            else { out += static_cast<char>(0xE0 | (code >> 12)); out += static_cast<char>(0x80 | ((code >> 6) & 0x3F)); out += static_cast<char>(0x80 | (code & 0x3F)); }
            break;
          }
          default: Fail(std::string("bad escape \\") + e);
          }
        }
        return out;
      }
      Value ParseValue(int depth) {
        if(depth > 100) Fail("nesting too deep");
        SkipWs();
        if(pos_ >= s_.size()) Fail("unexpected end of input");
        Value v;
        v.line = line_;
        const char c = s_[pos_];
        if(c == '{') {
          v.type = Value::kObject;
          ++pos_; SkipWs();
          if(pos_ < s_.size() && s_[pos_] == '}') { ++pos_; return v; }
          while(true) {
            SkipWs();
            if(pos_ >= s_.size() || s_[pos_] != '"') Fail("expected a string key");
            std::string key = ParseString();
            for(const auto& k : v.keys) if(k == key) Fail("duplicate key \"" + key + "\"");
            SkipWs();
            if(pos_ >= s_.size() || s_[pos_] != ':') Fail("expected ':' after key \"" + key + "\"");
            ++pos_;
            Value child = ParseValue(depth + 1);
            v.keys.push_back(key); v.vals.push_back(std::move(child));
            SkipWs();
            if(pos_ < s_.size() && s_[pos_] == ',') { ++pos_; continue; }
            if(pos_ < s_.size() && s_[pos_] == '}') { ++pos_; break; }
            Fail("expected ',' or '}'");
          }
        } else if(c == '[') {
          v.type = Value::kArray;
          ++pos_; SkipWs();
          if(pos_ < s_.size() && s_[pos_] == ']') { ++pos_; return v; }
          while(true) {
            v.arr.push_back(ParseValue(depth + 1));
            SkipWs();
            if(pos_ < s_.size() && s_[pos_] == ',') { ++pos_; continue; }
            if(pos_ < s_.size() && s_[pos_] == ']') { ++pos_; break; }
            Fail("expected ',' or ']'");
          }
        } else if(c == '"') {
          v.type = Value::kString; v.str = ParseString();
        } else if(Match("true"))  { v.type = Value::kBool; v.b = true;
        } else if(Match("false")) { v.type = Value::kBool; v.b = false;
        } else if(Match("null"))  { v.type = Value::kNull;
        } else if(c == '-' || (c >= '0' && c <= '9')) {
          char* end = nullptr;
          v.num = std::strtod(s_.c_str() + pos_, &end);
          if(end == s_.c_str() + pos_) Fail("bad number");
          pos_ = end - s_.c_str();
          v.type = Value::kNumber;
        } else Fail(std::string("unexpected character '") + c + "'");
        return v;
      }
    };

    inline Value Parse(const std::string& text) { return Parser(text).ParseDocument(); }
  }
}
#endif
