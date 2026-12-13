#pragma once

/**
 * @file test_utils.hpp
 * @brief Minimal self-contained test helpers (no external framework).
 */

#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <stdexcept>

namespace test {

    inline int g_failures = 0;
    inline int g_checks = 0;

    inline void check(const char* what, bool ok, int line)
    {
        ++g_checks;

        if (!ok)
        {
            ++g_failures;
            std::cerr << "FAIL (line " << line << ") " << what << '\n';
        }
    }

    inline void check_close(const char* what, double got, double expected, double tol, int line)
    {
        ++g_checks;

        if (std::abs(got - expected) > tol)
        {
            ++g_failures;
            std::cerr << "FAIL (line " << line << ") " << what << ": got " << got
                      << ", expected " << expected << " (tol " << tol << ")\n";
        }
    }

    inline void check_throws(const char* what, const std::function<void()>& f, int line)
    {
        ++g_checks;

        try
        {
            f();
        }
        catch (const std::invalid_argument&)
        {
            return;
        }

        ++g_failures;
        std::cerr << "FAIL (line " << line << ") " << what << ": expected std::invalid_argument\n";
    }

    /// Prints the summary and returns the process exit code.
    inline int summary()
    {
        std::cout << (g_checks - g_failures) << "/" << g_checks << " checks passed\n";

        return g_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
    }

} // namespace test

#define CHECK(cond)                     test::check(#cond, (cond), __LINE__)
#define CHECK_CLOSE(got, expected, tol) test::check_close(#got, (got), (expected), (tol), __LINE__)
#define CHECK_THROWS(expr)              test::check_throws(#expr, [&] { (void)(expr); }, __LINE__)
