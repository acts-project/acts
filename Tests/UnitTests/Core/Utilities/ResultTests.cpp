// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Utilities/Result.hpp"

#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <system_error>
#include <type_traits>
#include <utility>

using namespace std::string_literals;

namespace {

enum class MyError {
  Failure = 1,
  SomethingElse,
};

std::error_code make_error_code(MyError e) {
  return {static_cast<int>(e), std::generic_category()};
}

}  // namespace

namespace std {
// register with STL
template <>
struct is_error_code_enum<MyError> : std::true_type {};
}  // namespace std

using namespace Acts;

namespace ActsTests {

BOOST_AUTO_TEST_SUITE(UtilitiesSuite)

BOOST_AUTO_TEST_CASE(TestConstruction) {
  {
    using Result = Result<int, char>;

    Result res = Result::success(42);
    BOOST_CHECK_EQUAL(*res, 42);
    BOOST_CHECK_EQUAL(res.value(), 42);
    BOOST_CHECK(res.ok());
    res = Result::success('e');
    BOOST_CHECK_EQUAL(*res, 'e');
    BOOST_CHECK_EQUAL(res.value(), 'e');
    BOOST_CHECK(res.ok());
    res = Result::failure(42);
    BOOST_CHECK(!res.ok());
    BOOST_CHECK_EQUAL(res.error(), 42);
    BOOST_CHECK_THROW(res.value(), std::runtime_error);
    res = Result::failure('e');
    BOOST_CHECK(!res.ok());
    BOOST_CHECK_EQUAL(res.error(), 'e');
    BOOST_CHECK_THROW(res.value(), std::runtime_error);
  }

  {
    using Result = Result<double, std::string>;

    Result res1("hallo");
    BOOST_CHECK(!res1.ok());
    BOOST_CHECK_EQUAL(res1.error(), "hallo");
    BOOST_CHECK_THROW(res1.value(), std::runtime_error);
    res1 = Result::failure("hallo");
    BOOST_CHECK(!res1.ok());
    BOOST_CHECK_EQUAL(res1.error(), "hallo");
    BOOST_CHECK_THROW(res1.value(), std::runtime_error);

    Result res2(4.5);
    BOOST_CHECK(res2.ok());
    BOOST_CHECK(*res2 == 4.5);
    BOOST_CHECK(res2.value() == 4.5);
    res2 = Result::success(4.5);
    BOOST_CHECK(res2.ok());
    BOOST_CHECK_EQUAL(*res2, 4.5);
    BOOST_CHECK_EQUAL(res2.value(), 4.5);
  }
}

BOOST_AUTO_TEST_CASE(TestErrorCodes) {
  auto err1 = MyError::Failure;

  std::error_code ec = err1;

  {
    using Result = Result<double, MyError>;

    Result res(42.);
    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(*res, 42.);

    Result res2(err1);
    BOOST_CHECK(!res2.ok());
    BOOST_CHECK_EQUAL(res2.error(), err1);
    BOOST_CHECK_THROW(res2.value(), std::runtime_error);
  }

  {
    using Result = Result<double, std::error_code>;

    Result res(42.);
    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(*res, 42.);
    BOOST_CHECK_EQUAL(res.value(), 42u);
    res = 46.;
    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(*res, 46.);
    BOOST_CHECK_EQUAL(res.value(), 46u);

    Result res2(ec);
    BOOST_CHECK(!res2.ok());
    BOOST_CHECK_EQUAL(res2.error(), ec);
    BOOST_CHECK_EQUAL(res2.error(), err1);

    res2 = MyError::SomethingElse;
    BOOST_CHECK(!res2.ok());
    BOOST_CHECK_EQUAL(res2.error(), MyError::SomethingElse);
    BOOST_CHECK_NE(res2.error(), MyError::Failure);
  }

  {
    using Result = Result<double, const char*>;
    Result res{0.};
    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(*res, 0.0);

    res = 1.;
    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(*res, 1.0);

    Result res2{"blubb"};
    BOOST_CHECK(!res2.ok());
    BOOST_CHECK_EQUAL(res2.error(), "blubb");
    res2 = "sep";
    BOOST_CHECK(!res2.ok());
    BOOST_CHECK_EQUAL(res2.error(), "sep");
  }

  {
    using Result = Result<const char*, double>;
    Result res{0.};
    BOOST_CHECK(!res.ok());
    BOOST_CHECK_EQUAL(res.error(), 0.0);

    res = "blibb";
    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(res.value(), "blibb");

    Result res2{"blibb"};
    BOOST_CHECK(res2.ok());
    BOOST_CHECK_EQUAL(res2.value(), "blibb");

    res2 = 0.;
    BOOST_CHECK(!res2.ok());
    BOOST_CHECK_EQUAL(res2.error(), 0.0);
  }

  {
    using Result = Result<double, int>;
    Result res = Result::success(2);
    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(res.value(), 2.0);

    res = Result::failure(3);
    BOOST_CHECK(!res.ok());
    BOOST_CHECK_EQUAL(res.error(), 3);

    Result res2 = Result::failure(2);
    BOOST_CHECK(!res2.ok());
    BOOST_CHECK_EQUAL(res2.error(), 2);

    res2 = Result::success(3.3);
    BOOST_CHECK(res2.ok());
    BOOST_CHECK_EQUAL(res2.value(), 3.3);
  }

  {
    using Result = Result<double>;

    Result res(42.);
    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(*res, 42.);
    BOOST_CHECK_EQUAL(res.value(), 42u);
    res = 46.;
    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(*res, 46.);
    BOOST_CHECK_EQUAL(res.value(), 46u);

    Result res2(ec);
    BOOST_CHECK(!res2.ok());
    BOOST_CHECK_EQUAL(res2.error(), ec);
    BOOST_CHECK_EQUAL(res2.error(), err1);

    res2 = MyError::SomethingElse;
    BOOST_CHECK(!res2.ok());
    BOOST_CHECK_EQUAL(res2.error(), MyError::SomethingElse);
    BOOST_CHECK_NE(res2.error(), MyError::Failure);
  }

  {
    using Result = Result<std::string>;

    Result res("hallo");

    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(*res, "hallo");
    BOOST_CHECK_EQUAL(res.value(), "hallo");

    res = "something else";
    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(*res, "something else");
    BOOST_CHECK_EQUAL(res.value(), "something else");

    res = MyError::SomethingElse;
    BOOST_CHECK(!res.ok());
    BOOST_CHECK_EQUAL(res.error(), MyError::SomethingElse);
    BOOST_CHECK_NE(res.error(), MyError::Failure);
  }

  {
    using Result = Result<std::string, int>;

    Result res{"hallo"};
    BOOST_CHECK(res.ok());
    BOOST_CHECK_EQUAL(res.value(), "hallo");

    Result res2{4};
    BOOST_CHECK(!res2.ok());
    BOOST_CHECK_EQUAL(res2.error(), 4);
  }
}

struct NoCopy {
  explicit NoCopy(int i) : num(i) {}
  NoCopy(const NoCopy&) = delete;
  NoCopy& operator=(const NoCopy&) = delete;
  NoCopy(NoCopy&&) = default;
  NoCopy& operator=(NoCopy&&) = default;

  int num;
};

Result<NoCopy> make_nocopy(int i, bool v = true) {
  if (!v) {
    return MyError::Failure;
  }
  return NoCopy{i};
}

BOOST_AUTO_TEST_CASE(CopyBehaviour) {
  using Result = Result<NoCopy>;

  NoCopy n(5);
  Result res = std::move(n);
  BOOST_CHECK(res.ok());
  BOOST_CHECK_EQUAL((*res).num, res.value().num);

  res = make_nocopy(3);
  BOOST_CHECK(res.ok());
  BOOST_CHECK_EQUAL((*res).num, res.value().num);
  BOOST_CHECK_EQUAL((*res).num, 3);

  res = NoCopy(-4);
  BOOST_CHECK(res.ok());
  BOOST_CHECK_EQUAL((*res).num, res.value().num);
  BOOST_CHECK_EQUAL((*res).num, -4.);

  NoCopy n2 = make_nocopy(7).value();
  BOOST_CHECK_EQUAL(n2.num, 7);
  BOOST_REQUIRE_THROW(make_nocopy(6, false).value();, std::runtime_error);

  Result n4r = make_nocopy(8);
  BOOST_CHECK(n4r.ok());
  BOOST_CHECK_EQUAL((*n4r).num, 8);
  NoCopy n4 = std::move(n4r.value());
  BOOST_CHECK_EQUAL(n4.num, 8);
}

Result<void> void_res_func(int b) {
  if (b > 5) {
    return MyError::SomethingElse;
  }
  return {};
}

BOOST_AUTO_TEST_CASE(VoidResult) {
  using Result = Result<void>;

  Result res;
  BOOST_CHECK(res.ok());

  Result res2 = Result::success();
  BOOST_CHECK(res2.ok());

  res = MyError::Failure;
  BOOST_CHECK(!res.ok());
  BOOST_CHECK_EQUAL(res.error(), MyError::Failure);

  Result res3 = Result::failure(MyError::SomethingElse);
  BOOST_CHECK(!res3.ok());
  BOOST_CHECK_EQUAL(res3.error(), MyError::SomethingElse);

  Result res4 = void_res_func(4);
  BOOST_CHECK(res4.ok());

  Result res5 = void_res_func(42);
  BOOST_CHECK(!res5.ok());
  BOOST_CHECK_EQUAL(res5.error(), MyError::SomethingElse);
}

BOOST_AUTO_TEST_CASE(BoolResult) {
  using Result = Result<bool>;

  Result res = Result::success(false);
  BOOST_CHECK(res.ok());
  BOOST_CHECK_EQUAL(*res, false);

  res = Result::success(true);
  BOOST_CHECK(res.ok());
  BOOST_CHECK_EQUAL(*res, true);

  res = Result::failure(MyError::Failure);
  BOOST_CHECK(!res.ok());
  BOOST_CHECK_EQUAL(res.error(), MyError::Failure);
}

BOOST_AUTO_TEST_CASE(ImplicitResultConversions) {
  using R = Acts::Result<bool>;
  static_assert(std::is_convertible_v<bool, R>);
  static_assert(std::is_convertible_v<MyError, R>);
  static_assert(std::is_convertible_v<std::error_code, R>);
  static_assert(!std::is_convertible_v<int, R>);
  static_assert(!std::is_assignable_v<R&, int*>);
  static_assert(!std::is_convertible_v<std::string, R>);
  static_assert(!std::is_convertible_v<double, Acts::Result<int>>);
  static_assert(!std::is_convertible_v<int, Acts::Result<double, int>>);
  static_assert(!std::is_assignable_v<Acts::Result<int, int>&, int>);

  R result = false;
  BOOST_REQUIRE(result.ok());
  BOOST_CHECK(!result.value());
  result = MyError::Failure;
  BOOST_REQUIRE(!result.ok());
  BOOST_CHECK_EQUAL(result.error(), MyError::Failure);

  const std::error_code error = result.error();
  R forwarded = error;
  BOOST_REQUIRE(!forwarded.ok());
  BOOST_CHECK_EQUAL(forwarded.error(), error);
  forwarded = true;
  BOOST_REQUIRE(forwarded.ok());
  BOOST_CHECK(forwarded.value());
}

BOOST_AUTO_TEST_CASE(OptionalErrorInput) {
  auto validate = [](std::optional<std::error_code> error) -> Result<void> {
    return error;
  };
  const std::error_code error = MyError::Failure;
  BOOST_CHECK(validate(std::nullopt).ok());
  BOOST_CHECK(!validate(std::error_code{}).ok());
  auto result = validate(error);
  BOOST_REQUIRE(!result.ok());
  BOOST_CHECK_EQUAL(result.error(), error);
  result = std::optional<std::error_code>{};
  BOOST_REQUIRE(result.ok());
  result = std::optional{MyError::Failure};
  BOOST_REQUIRE(!result.ok());
  BOOST_CHECK_EQUAL(result.error(), error);
  result = std::nullopt;
  BOOST_CHECK(result.ok());
}

BOOST_AUTO_TEST_CASE(IdenticalValueAndErrorTypes) {
  using R = Acts::Result<int, int>;
  R result = R::success(42);
  BOOST_REQUIRE(result.ok());
  BOOST_CHECK_EQUAL(*result, 42);
  BOOST_CHECK_EQUAL(result.value(), 42);
  result = R::failure(42);
  BOOST_REQUIRE(!result.ok());
  BOOST_CHECK_EQUAL(result.error(), 42);
  BOOST_CHECK_THROW(result.value(), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(ValueSurvivesThrowingErrorMove) {
  struct Error {
    bool fail = false;
    Error() = default;
    Error(Error&& other) {
      if (other.fail) {
        throw std::runtime_error("move failed");
      }
    }
    Error& operator=(Error&&) = default;
  };
  using R = Acts::Result<int, Error>;
  static_assert(!std::is_move_assignable_v<Acts::Result<Error, Error>>);
  auto result = R::success(42);
  auto failure = R::failure(Error{});
  failure.error().fail = true;
  BOOST_CHECK_THROW(result = std::move(failure), std::runtime_error);
  BOOST_REQUIRE(result.ok());
  BOOST_CHECK_EQUAL(result.value(), 42);
}

BOOST_AUTO_TEST_CASE(ValueOrResult) {
  using Result = Result<int>;

  Result res = Result::success(5);
  BOOST_CHECK_EQUAL(res.value_or(42), 5);

  res = Result::failure(MyError::Failure);
  BOOST_CHECK_EQUAL(res.value_or(42), 42);

  BOOST_CHECK_EQUAL(Result::success(5).value_or(42), 5);
  BOOST_CHECK_EQUAL(Result::failure(MyError::Failure).value_or(42), 42);

  int val = 25;
  const int cval = 30;

  BOOST_CHECK_EQUAL(Result::success(5).value_or(val), 5);
  BOOST_CHECK_EQUAL(Result::success(5).value_or(cval), 5);
  BOOST_CHECK_EQUAL(Result::failure(MyError::Failure).value_or(val), 25);
  BOOST_CHECK_EQUAL(Result::failure(MyError::Failure).value_or(cval), 30);

  res = Result::success(5);

  BOOST_CHECK_EQUAL(res.value_or(val), 5);
  BOOST_CHECK_EQUAL(&(res.value_or(val)), &res.value());
  BOOST_CHECK_EQUAL(res.value_or(cval), 5);
  BOOST_CHECK_EQUAL(&(res.value_or(cval)), &res.value());

  res = Result::failure(MyError::Failure);

  BOOST_CHECK_EQUAL(res.value_or(val), 25);
  BOOST_CHECK_EQUAL(res.value_or(cval), 30);
  BOOST_CHECK_EQUAL(&(res.value_or(val)), &val);
  BOOST_CHECK_EQUAL(&(res.value_or(cval)), &cval);
}

BOOST_AUTO_TEST_CASE(TransformResult) {
  using Result = Result<int>;

  auto f1 = [](int x) { return 2 * x; };

  Result res = Result::success(5);
  Result res2 = res.transform(f1);
  BOOST_CHECK(res2.ok());
  BOOST_CHECK_EQUAL(*res2, 10);

  res = Result::failure(MyError::Failure);
  res2 = res.transform(f1);
  BOOST_CHECK(!res2.ok());

  BOOST_CHECK(Result::success(5).transform(f1).ok());
  BOOST_CHECK_EQUAL(Result::success(5).transform(f1).value(), 10);

  BOOST_CHECK(!Result::failure(MyError::Failure).transform(f1).ok());
}

BOOST_AUTO_TEST_CASE(AndThenResult) {
  using Result1 = Result<int>;
  using Result2 = Result<std::string>;

  auto f1 = [](int x) -> Result2 {
    return Result2::success("hello " + std::to_string(x));
  };
  auto f2 = [](int) -> Result2 { return Result2::failure(MyError::Failure); };

  Result1 res = Result1::success(5);
  Result2 res2 = res.and_then(f1);
  BOOST_CHECK(res2.ok());
  BOOST_CHECK_EQUAL(*res2, "hello 5");

  res2 = res.and_then(f2);
  BOOST_CHECK(!res2.ok());

  res = Result1::failure(MyError::Failure);
  res2 = res.and_then(f1);
  BOOST_CHECK(!res2.ok());

  res2 = res.and_then(f2);
  BOOST_CHECK(!res2.ok());

  BOOST_CHECK(Result1::success(5).and_then(f1).ok());
  BOOST_CHECK_EQUAL(Result1::success(5).and_then(f1).value(), "hello 5");

  BOOST_CHECK(!Result1::success(5).and_then(f2).ok());

  BOOST_CHECK(!Result1::failure(MyError::Failure).and_then(f1).ok());

  BOOST_CHECK(!Result1::failure(MyError::Failure).and_then(f2).ok());
}
BOOST_AUTO_TEST_CASE(MonadicVoidResult) {
  using R = Acts::Result<void, int>;
  int calls = 0;
  auto next = [&] {
    ++calls;
    return Acts::Result<int, int>::success(42);
  };
  auto success = R::success().and_then(next).transform([&](int n) {
    BOOST_CHECK_EQUAL(n, 42);
    ++calls;
  });
  static_assert(std::same_as<decltype(success), R>);
  BOOST_CHECK(success.ok());
  auto failure = R::failure(3).and_then(next).transform([](int) {});
  BOOST_REQUIRE(!failure.ok());
  BOOST_CHECK_EQUAL(failure.error(), 3);
  BOOST_CHECK_EQUAL(calls, 2);
  BOOST_CHECK_EQUAL(success.transform([] { return 7; }).value(), 7);
}

BOOST_AUTO_TEST_CASE(MonadicErrorHandling) {
  using R = Acts::Result<std::unique_ptr<int>, int>;
  using S = Acts::Result<std::unique_ptr<int>, std::string>;
  int calls = 0;
  auto recover = [&](int error) {
    ++calls;
    return S::success(std::make_unique<int>(error));
  };
  auto recovered = R::failure(7).or_else(recover);
  BOOST_REQUIRE(recovered.ok());
  BOOST_CHECK_EQUAL(**recovered, 7);
  auto forwarded = R::success(std::make_unique<int>(5)).or_else(recover);
  BOOST_REQUIRE(forwarded.ok());
  BOOST_CHECK_EQUAL(**forwarded, 5);
  BOOST_CHECK_EQUAL(calls, 1);

  auto mapped =
      R::failure(9).transform_error([](int e) { return std::to_string(e); });
  static_assert(std::same_as<decltype(mapped), S>);
  BOOST_REQUIRE(!mapped.ok());
  BOOST_CHECK_EQUAL(mapped.error(), "9");
  auto done = Acts::Result<void, int>::failure(1)
                  .transform_error([](int) { return std::make_unique<int>(2); })
                  .or_else([](std::unique_ptr<int> e) {
                    BOOST_CHECK_EQUAL(*e, 2);
                    return Acts::Result<void>::success();
                  });
  BOOST_CHECK(done.ok());
}

BOOST_AUTO_TEST_CASE(TransformOwnsReturnedReference) {
  auto result = Acts::Result<int>::success(42);
  auto copy =
      result.transform([](const int& value) -> const int& { return value; });
  result.value() = 0;
  BOOST_CHECK_EQUAL(copy.value(), 42);
}

BOOST_AUTO_TEST_CASE(ThrowingPayloadMoves) {
  struct Payload {
    bool fail = false;
    Payload() = default;
    Payload(Payload&& other) {
      if (other.fail) {
        throw std::runtime_error("move construction failed");
      }
    }
    Payload& operator=(Payload&& other) {
      if (other.fail) {
        throw std::runtime_error("move assignment failed");
      }
      return *this;
    }
  };

  using ValueResult = Acts::Result<Payload>;
  using ErrorResult = Acts::Result<void, Payload>;
  static_assert(!std::is_nothrow_move_constructible_v<ValueResult>);
  static_assert(!std::is_nothrow_move_assignable_v<ValueResult>);
  static_assert(!std::is_nothrow_move_constructible_v<ErrorResult>);
  static_assert(!std::is_nothrow_move_assignable_v<ErrorResult>);
  static_assert(std::is_nothrow_move_constructible_v<Acts::Result<int>>);
  static_assert(std::is_nothrow_move_assignable_v<Acts::Result<int>>);
  static_assert(std::is_nothrow_move_constructible_v<Acts::Result<void>>);
  static_assert(std::is_nothrow_move_assignable_v<Acts::Result<void>>);

  auto value = ValueResult::success(Payload{});
  value.value().fail = true;
  BOOST_CHECK_THROW(ValueResult moved(std::move(value)), std::runtime_error);
  auto valueDestination = ValueResult::success(Payload{});
  BOOST_CHECK_THROW(valueDestination = std::move(value), std::runtime_error);

  auto error = ErrorResult::failure(Payload{});
  error.error().fail = true;
  BOOST_CHECK_THROW(ErrorResult moved(std::move(error)), std::runtime_error);
  auto errorDestination = ErrorResult::failure(Payload{});
  BOOST_CHECK_THROW(errorDestination = std::move(error), std::runtime_error);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
