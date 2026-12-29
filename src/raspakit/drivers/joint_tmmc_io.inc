// Internal to the two TMMC driver translation units, after their standard-library imports.
namespace
{
// A dedicated, inherited local socket per worker. A peer exit is an error, never a partial estimate.
// Both ends run the same executable, with identical vector sizes derived from the input.
void jointIO(int socket, void* data, std::size_t bytes, bool sending)
{
  auto p = static_cast<char*>(data);
  while (bytes)
  {
    const auto n = sending ? ::send(socket, p, bytes, MSG_NOSIGNAL) : ::recv(socket, p, bytes, 0);
    if (n < 0 && errno == EINTR) continue;
    if (n <= 0) throw std::runtime_error("Joint ParallelTMMC lost a walker or its coordinator");
    bytes -= static_cast<std::size_t>(n);
    p += n;
  }
}

template <typename T>
void jointVector(int socket, std::vector<T>& values, bool sending)
{
  jointIO(socket, values.data(), values.size() * sizeof(T), sending);
}
}  // namespace
