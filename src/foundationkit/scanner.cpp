module;

module scanner;

import std;

import finite_value;

import characterset;

Scanner::Scanner(const std::string& content, const CharacterSet& charactersToBeSkipped)
    : _charactersToBeSkipped(charactersToBeSkipped)
{
  _string = content;
  _scanLocation = _string.cbegin();
}

std::string::const_iterator Scanner::find_first_not_of(const std::string& chars, const std::string& text,
                                                       std::string::const_iterator location)
{
  std::string::const_iterator it = location;
  std::string::const_iterator end = text.cend();
  while (it != end)
  {
    if (chars.contains(*it) == false) return it;
    ++it;
  }

  return text.cend();
}

std::string::const_iterator Scanner::find_first_of(const std::string& chars, const std::string& text,
                                                   std::string::const_iterator location)
{
  std::string::const_iterator it = location;
  std::string::const_iterator end = text.cend();
  while (it != end)
  {
    if (chars.contains(*it)) return it;
    ++it;
  }

  return text.cend();
}

bool Scanner::scanCharacters(const CharacterSet& set, std::string& into)
{
  std::string::const_iterator found = find_first_not_of(set.string(), _string, _scanLocation);

  // the characters of the set up to the next other character, or up to the end of the string; none at all (the
  // next character is not in the set, or the string is done) is no match, as for the other scans
  if (found == _scanLocation || _scanLocation >= _string.cend())
  {
    into = std::string("");
    return false;
  }
  into = std::string(_scanLocation, found);
  _scanLocation = found;
  return true;
}

bool Scanner::scanLine(std::string& into)
{
  // A line ends at a newline, at a carriage return followed by one (Windows), or at a carriage return alone (a
  // file with those line ends was one line, the carriage returns inside it).
  const std::string::const_iterator from = std::min(_scanLocation, _string.cend());
  std::string::const_iterator newlineLocation =
      std::find_if(from, _string.cend(), [](char c) { return c == '\n' || c == '\r'; });

  // nothing left
  if (_scanLocation >= _string.cend())
  {
    into = std::string("");
    return false;
  }

  // the last line need not end with a newline
  if (newlineLocation >= _string.cend())
  {
    into = std::string(_scanLocation, _string.cend());
    _scanLocation = _string.cend();
  }
  else
  {
    into = std::string(_scanLocation, newlineLocation);
    const bool windows = *newlineLocation == '\r' && (newlineLocation + 1) != _string.cend() &&
                         *(newlineLocation + 1) == '\n';
    _scanLocation = newlineLocation + (windows ? 2 : 1);
  }
  return true;
}

bool Scanner::scanUpToCharacters(const CharacterSet& set, std::string& into)
{
  std::string::const_iterator found = find_first_not_of(_charactersToBeSkipped.string(), _string, _scanLocation);

  if (found >= _string.cend())
  {
    _scanLocation = _string.cend();
    into = std::string("");
    return false;
  }

  _scanLocation = found;

  // up to the next character of the set, or up to the end of the string (the last token need not be followed by
  // a delimiter)
  found = find_first_of(set.string(), _string, _scanLocation);
  into = std::string(_scanLocation, found);
  _scanLocation = found;
  // nothing scanned (the location is at a character of the set): no match, as for the other scans, or a loop over the
  // tokens stood still at a delimiter that is not skipped
  return !into.empty();
}

bool Scanner::isAtEnd() { return _scanLocation >= _string.cend(); }

bool Scanner::scanDouble(double& value)
{
  std::string::const_iterator found = find_first_not_of(_charactersToBeSkipped.string(), _string, _scanLocation);

  if (found >= _string.cend())
  {
    _scanLocation = _string.cend();
    return false;
  }

  _scanLocation = found;

  // the token runs up to the next skipped character or to the end of the string
  found = find_first_of(_charactersToBeSkipped.string(), _string, _scanLocation);
  // parsed in place; the library parser is the fallback for the forms 'from_chars' does not take (a leading plus,
  // a leading space), so what was accepted before is accepted still
  const char* first = std::to_address(_scanLocation);
  const char* last = std::to_address(found);
  _scanLocation = found;
  // into a local: from_chars writes what it read of a token it then turns out not to take whole
  double parsed{};
  if (const std::from_chars_result result = std::from_chars(first, last, parsed);
      result.ec == std::errc{} && result.ptr == last)
  {
    // a number, not "nan" or "inf", which the parsers take: as a coordinate, a cell length or an occupancy of a
    // malformed file they went on into the arithmetic
    if (!isFiniteValue(parsed))
    {
      _scanLocation = std::next(_string.cbegin(), first - std::to_address(_string.cbegin()));
      return false;
    }
    value = parsed;
    return true;
  }
  // the whole token or nothing: the library parser stops at the first character it cannot read ('3.5' scanned as
  // the integer 3, '3abc' as 3), and a token that is not a number is left to be scanned as something else
  std::string into = std::string(first, last);
  const auto refuse = [&]
  {
    _scanLocation = std::next(_string.cbegin(), first - std::to_address(_string.cbegin()));
    return false;
  };
  try
  {
    std::size_t used = 0;
    const double converted = std::stod(into, &used);
    if (into.find_first_not_of(" \t\n\r\f\v", used) != std::string::npos) return refuse();
    // (nor a hexadecimal float, "0x1p10", which this parser takes as well)
    if (!isFiniteValue(converted) || into.find_first_of("xX") != std::string::npos) return refuse();
    value = converted;
  }
  catch ([[maybe_unused]] std::invalid_argument const& e)
  {
    return refuse();
  }
  catch ([[maybe_unused]] std::out_of_range const& e)
  {
    return refuse();
  }
  return true;
}

bool Scanner::scanInt(int& value)
{
  std::string::const_iterator found = find_first_not_of(_charactersToBeSkipped.string(), _string, _scanLocation);

  if (found >= _string.cend())
  {
    _scanLocation = _string.cend();
    return false;
  }

  _scanLocation = found;

  // the token runs up to the next skipped character or to the end of the string
  found = find_first_of(_charactersToBeSkipped.string(), _string, _scanLocation);
  // parsed in place; the library parser is the fallback for the forms 'from_chars' does not take (a leading plus,
  // a leading space), so what was accepted before is accepted still
  const char* first = std::to_address(_scanLocation);
  const char* last = std::to_address(found);
  _scanLocation = found;
  // into a local: from_chars writes what it read of a token it then turns out not to take whole
  int parsed{};
  if (const std::from_chars_result result = std::from_chars(first, last, parsed);
      result.ec == std::errc{} && result.ptr == last)
  {
    value = parsed;
    return true;
  }
  // the whole token or nothing: the library parser stops at the first character it cannot read ('3.5' scanned as
  // the integer 3, '3abc' as 3), and a token that is not a number is left to be scanned as something else
  std::string into = std::string(first, last);
  const auto refuse = [&]
  {
    _scanLocation = std::next(_string.cbegin(), first - std::to_address(_string.cbegin()));
    return false;
  };
  try
  {
    std::size_t used = 0;
    const int converted = std::stoi(into, &used);
    if (into.find_first_not_of(" \t\n\r\f\v", used) != std::string::npos) return refuse();
    value = converted;
  }
  catch ([[maybe_unused]] std::invalid_argument const& e)
  {
    return refuse();
  }
  catch ([[maybe_unused]] std::out_of_range const& e)
  {
    return refuse();
  }
  return true;
}
