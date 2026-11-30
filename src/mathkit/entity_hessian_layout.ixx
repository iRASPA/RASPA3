module;

export module entity_hessian_layout;

import std;

/**
 * Row-major layout for an asymmetric dense Hessian matrix.
 */
export struct layout_entity_hessian
{
  template <class Extents>
    requires(Extents::rank() == 2)
  struct mapping
  {
    using extents_type = Extents;
    using size_type = typename extents_type::size_type;
    using index_type = typename extents_type::index_type;
    using rank_type = typename extents_type::rank_type;
    using layout_type = layout_entity_hessian;

    std::size_t nDofs{};

    // (static extents are those of the type: left at zero, every row of a default-built mapping was row 0)
    constexpr mapping() noexcept : nDofs(extents_type{}.extent(1)) {}

    // The stride of a row is the number of columns, so that extents that are not square (which dynamic ones
    // can be) still address every element once and stay inside the required span.
    constexpr mapping(const extents_type& extents) noexcept : nDofs(extents.extent(1)), _extents(extents)
    {
      if constexpr (extents_type::rank_dynamic() == 0)
      {
        static_assert(extents_type::static_extent(0) == extents_type::static_extent(1));
      }
    }

    constexpr const extents_type &extents() const noexcept { return _extents; }

    constexpr size_type required_span_size() const noexcept { return _extents.extent(0) * nDofs; }

    constexpr size_type operator()(size_type i, size_type j) const noexcept { return i * nDofs + j; }

    // the LayoutMapping observers: row-major storage of every element exactly once, with strides (nDofs, 1)
    static constexpr bool is_always_unique() noexcept { return true; }
    static constexpr bool is_always_exhaustive() noexcept { return true; }
    static constexpr bool is_always_strided() noexcept { return true; }

    static constexpr bool is_unique() noexcept { return true; }
    static constexpr bool is_exhaustive() noexcept { return true; }
    static constexpr bool is_strided() noexcept { return true; }

    constexpr size_type stride(rank_type r) const noexcept { return r == 0 ? nDofs : 1; }

   private:
    extents_type _extents{};
  };
};
