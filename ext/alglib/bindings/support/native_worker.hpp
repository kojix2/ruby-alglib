#pragma once

#include <rice/rice.hpp>
#include <ruby/thread.h>
#include <exception>

namespace ruby_alglib
{
template <typename Work>
void without_gvl(Work work)
{
    struct Worker
    {
        Work &work;
        std::exception_ptr exception;
    };
    Worker worker{work, {}};
    auto invoke = +[](void *input) -> void * {
        auto &job = *static_cast<Worker *>(input);
        try
        {
            job.work();
        }
        catch (...)
        {
            job.exception = std::current_exception();
        }
        return nullptr;
    };
    Rice::detail::protect(rb_thread_call_without_gvl, invoke, static_cast<void *>(&worker),
                          static_cast<rb_unblock_function_t *>(nullptr), static_cast<void *>(nullptr));
    if (worker.exception)
    {
        std::rethrow_exception(worker.exception);
    }
}
}
