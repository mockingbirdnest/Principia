// Test for link:../astronomy/date_time.ixx

import std;

import "gmock/gmock.h";
import "gtest/gtest.h";

import principia.astronomy.date_time;

namespace principia {
namespace astronomy {

using ::testing::AllOf;
using ::testing::Eq;
using ::testing::Property;
using namespace principia::astronomy::_date_time;

class CalendarTest : public testing::Test {};

using CalendarDeathTest = CalendarTest;

TEST_F(CalendarDeathTest, InvalidCalendarDate) {
  EXPECT_DEATH(Date::Parse("2001-04-00"), "day >= 1");
  EXPECT_DEATH(Date::Parse("2001-02-29"), "day <= month_length");
  EXPECT_DEATH(Date::Parse("2001-03-32"), "day <= month_length");
  EXPECT_DEATH(Date::Parse("2001-04-31"), "day <= month_length");
  EXPECT_DEATH(Date::Parse("2001-00-01"), "month >= 1");
  EXPECT_DEATH(Date::Parse("2001-13-01"), "month <= 12");
  EXPECT_DEATH(Date::Parse("2001-00-01"), "month >= 1");
  EXPECT_DEATH(Date::Parse("1582-01-01"), "year >= 1583");
}

TEST_F(CalendarDeathTest, InvalidTime) {
  EXPECT_DEATH(TimeOfDay::Parse("25:00:00"), "hour_ <= 23");
  EXPECT_DEATH(TimeOfDay::Parse("24:01:00"), "minute_ == 0");
  EXPECT_DEATH(TimeOfDay::Parse("24:00:01"), "second_ == 0");
  EXPECT_DEATH(TimeOfDay::Parse("00:60:00"), "minute_ <= 59");
  EXPECT_DEATH(TimeOfDay::Parse("00:00:60"), "second_ <= 59");
  EXPECT_DEATH(TimeOfDay::Parse("23:59:61"), "second_ == 60");
}

TEST_F(CalendarDeathTest, InvalidDateTime) {
  EXPECT_DEATH(DateTime::Parse("2001-01-01T23:59:60"),
               "date_.day.. == month_length.date_.year.., date_.month..");
}

TEST_F(CalendarDeathTest, InvalidJulianDate) {
  EXPECT_DEATH(JulianDate::Parse("JD12.3.4"), "!has_decimal_mark");
  EXPECT_DEATH(JulianDate::Parse("MJD1234S.6"), "false");
  EXPECT_DEATH(JulianDate::Parse("JD2455200.6234567013888"),
               "digits <= std::numeric_limits");
}

TEST_F(CalendarTest, OrdinalDate) {
  EXPECT_THAT("1999-365"_Date, Eq("1999-12-31"_Date));
  EXPECT_THAT("2000-001"_Date, Eq("2000-01-01"_Date));
  EXPECT_THAT("2000-002"_Date, Eq("2000-01-02"_Date));
  EXPECT_THAT("2000-003"_Date, Eq("2000-01-03"_Date));
  EXPECT_THAT("2000-366"_Date, Eq("2000-12-31"_Date));
}

TEST_F(CalendarTest, WeekDate) {
  EXPECT_THAT("1999-W52-5"_Date, Eq("1999-12-31"_Date));
  EXPECT_THAT("1999-W52-6"_Date, Eq("2000-01-01"_Date));
  EXPECT_THAT("1999-W52-7"_Date, Eq("2000-01-02"_Date));
  EXPECT_THAT("2000-W01-1"_Date, Eq("2000-01-03"_Date));
}

TEST_F(CalendarTest, Julian) {
  // Inter gravissimas.  Equivalent dates compare equal, so we explicitly check
  // the fields.
  EXPECT_THAT("J1582-10-03"_Date.next_day(),
              AllOf(Property(&Date::calendar, Calendar::Julian),
                    Property(&Date::year, 1582),
                    Property(&Date::month, 10),
                    Property(&Date::day, 4)));
  EXPECT_THAT("J1582-10-03"_Date.next_day().next_day(),
              AllOf(Property(&Date::calendar, Calendar::Gregorian),
                    Property(&Date::year, 1582),
                    Property(&Date::month, 10),
                    Property(&Date::day, 15)));

  // Newton’s birthday.
  EXPECT_THAT("J1642-12-25"_Date, Eq("G1643-01-04"_Date));
  // JD0 is noon on the 1st of January, 4713 BC in the proleptic Julian
  // calendar; JD0.5 is the start of the 2nd, and -4712 is 4713 BC because of
  // year 0.
  EXPECT_THAT("J-4712-01-02"_Date.jd(), Eq(0.5));
}

TEST_F(CalendarTest, Output) {
  EXPECT_THAT((std::stringstream() << "20000101"_Date).str(), Eq("2000-01-01"));
  EXPECT_THAT((std::stringstream() << "+2000-001"_Date).str(),
              Eq("2000-01-01"));
  EXPECT_THAT((std::stringstream() << "J1642-12-25"_Date).str(),
              Eq("J1642-12-25"));
  EXPECT_THAT((std::stringstream() << "G1643-01-04"_Date).str(),
              Eq("1643-01-04"));
  EXPECT_THAT((std::stringstream() << "J1582-10-04"_Date).str(),
              Eq("J1582-10-04"));
  EXPECT_THAT((std::stringstream() << "J1582-10-04"_Date.next_day()).str(),
              Eq("G1582-10-15"));

  EXPECT_THAT((std::stringstream() << Date::JD(0.5)).str(),
              Eq("J-4712-01-02"));
}

TEST_F(CalendarTest, RoundTrip) {
  for (Date date = Date::JD(0.5); date < "2021-06-10"_Date;
       date = date.next_day()) {
    std::string const date_string = (std::stringstream() << date).str();
    EXPECT_THAT(Date::Parse(date_string), Eq(date));
  }
}

}  // namespace astronomy
}  // namespace principia
