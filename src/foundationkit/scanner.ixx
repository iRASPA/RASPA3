module;

export module scanner;

import std;

import characterset;

export class Scanner
{
 public:
  Scanner(const std::string& content, const CharacterSet& charactersToBeSkipped);
  // the scan location is an iterator into _string, so copies and moves must rebase it onto their own buffer
  Scanner(const Scanner& other)
      : _charactersToBeSkipped(other._charactersToBeSkipped),
        _displayName(other._displayName),
        _string(other._string),
        _scanLocation(_string.cbegin() + (other._scanLocation - other._string.cbegin()))
  {
  }
  Scanner(Scanner&& other) noexcept
      : _charactersToBeSkipped(std::move(other._charactersToBeSkipped)), _displayName(std::move(other._displayName))
  {
    std::ptrdiff_t offset = other._scanLocation - other._string.cbegin();
    _string = std::move(other._string);
    _scanLocation = _string.cbegin() + offset;
    other._string.clear();
    other._scanLocation = other._string.cbegin();
  }
  Scanner& operator=(const Scanner& other)
  {
    if (this != &other)
    {
      std::ptrdiff_t offset = other._scanLocation - other._string.cbegin();
      _charactersToBeSkipped = other._charactersToBeSkipped;
      _displayName = other._displayName;
      _string = other._string;
      _scanLocation = _string.cbegin() + offset;
    }
    return *this;
  }
  Scanner& operator=(Scanner&& other) noexcept
  {
    if (this != &other)
    {
      std::ptrdiff_t offset = other._scanLocation - other._string.cbegin();
      _charactersToBeSkipped = std::move(other._charactersToBeSkipped);
      _displayName = std::move(other._displayName);
      _string = std::move(other._string);
      _scanLocation = _string.cbegin() + offset;
      other._string.clear();
      other._scanLocation = other._string.cbegin();
    }
    return *this;
  }
  const std::string& string() const { return _string; }
  std::string::const_iterator scanLocation() const { return _scanLocation; }
  void setScanLocation(std::string::const_iterator location) { _scanLocation = location; }
  bool scanCharacters(const CharacterSet& set, std::string& into);
  bool scanLine(std::string& into);
  bool scanUpToCharacters(const CharacterSet& set, std::string& into);
  bool isAtEnd();
  bool scanDouble(double& value);
  bool scanInt(int& value);
  const std::string displayName() { return _displayName; }

 private:
  CharacterSet _charactersToBeSkipped;
  std::string _displayName;
  std::string _string;
  std::string::const_iterator _scanLocation;

  std::string::const_iterator find_first_not_of(const std::string& chars, const std::string& text,
                                                std::string::const_iterator location);
  std::string::const_iterator find_first_of(const std::string& chars, const std::string& text,
                                            std::string::const_iterator location);
};
