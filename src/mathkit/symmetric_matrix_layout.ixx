module;

#include <cassert>

export module symmetric_matrix_layout;

import std;

export struct layout_symmetric_matrix
{
  template <class Extents>
    requires(Extents::rank() == 2)

  struct mapping
  {
    using extents_type = Extents;
    using index_type = typename extents_type::index_type;
    using size_type = typename extents_type::size_type;
    using rank_type = typename extents_type::rank_type;
    using layout_type = layout_symmetric_matrix;

    // (the members a layout mapping has to have: without the default constructor and the comparison an mdspan of
    // static extents could not be made from a pointer alone)
    constexpr mapping() noexcept
        : _extents(extents_type{}), n(std::max(extents_type{}.extent(0), extents_type{}.extent(1)))
    {
    }

    // n is the larger of the two extents: every index the extents allow then lies inside the span this mapping
    // asks for (with the assertion compiled out, extents (2, 3) asked for 3 elements and indexed the sixth)
    constexpr mapping(const extents_type &extents) noexcept
        : _extents(extents), n(std::max(extents.extent(0), extents.extent(1)))
    {
      if constexpr (extents_type::rank_dynamic() == 0)
      {
        static_assert(extents_type::static_extent(0) == extents_type::static_extent(1));
      }
      else
      {
        assert(_extents.extent(0) == _extents.extent(1));
      }
    }

    constexpr const extents_type &extents() const noexcept { return _extents; }

    constexpr size_type required_span_size() const noexcept { return n * (n + 1) / 2; }

    constexpr size_type operator()(size_type i, size_type j) const noexcept
    {
      if (i < j) std::swap(i, j);
      return i * (i + 1) / 2 + j;
    }

    static constexpr bool is_always_unique() noexcept { return false; }
    static constexpr bool is_always_exhaustive() noexcept { return true; }
    static constexpr bool is_always_strided() noexcept { return false; }

    template <class OtherExtents>
    friend constexpr bool operator==(const mapping &lhs, const mapping<OtherExtents> &rhs) noexcept
    {
      return lhs.extents() == rhs.extents();
    }

    static constexpr bool is_unique() noexcept { return false; }
    static constexpr bool is_exhaustive() noexcept { return true; }
    static constexpr bool is_strided() noexcept { return false; }

   private:
    extents_type _extents;
    std::size_t n;
  };
};
