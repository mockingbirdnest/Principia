export module principia.journal.concepts;

namespace principia {
namespace journal {
namespace _concepts {
namespace internal {
export {

template<typename P>
concept has_in = requires {
  typename P::In;
};

template<typename P>
concept has_out = requires {
  typename P::Out;
};

template<typename P>
concept has_return = requires {
  typename P::Return;
};

}  // export
}  // namespace internal

export using internal::has_in;
export using internal::has_out;
export using internal::has_return;

}  // namespace _concepts
}  // namespace journal
}  // namespace principia
