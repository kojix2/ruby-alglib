#pragma once

#include <rice/rice.hpp>
#include <stdexcept>

namespace ruby_alglib
{
// A native step runs to completion before control passes to Ruby. The state
// remains positioned at its outstanding request if a Ruby callback raises.
template <typename Protocol>
class ReverseCommunication
{
public:
    using NativeState = typename Protocol::NativeState;

    explicit ReverseCommunication(const NativeState &initial) : native(initial) {}

    Rice::Object iterate(Rice::Object reply)
    {
        BusyGuard guard(busy);
        return step(reply);
    }

    void solve(Rice::Object callback)
    {
        if (!callback.respond_to("call"))
        {
            throw std::invalid_argument("callback must respond to call");
        }
        drive([&callback](Rice::Object query) { return callback.vcall("call", Rice::Array(query)); });
    }

    template <typename Handler>
    void drive(Handler handler)
    {
        BusyGuard guard(busy);
        Rice::Object query = phase == Phase::Waiting ? Protocol::request(native) : step(Rice::Object(Qnil));
        while (!query.is_nil())
        {
            query = step(handler(query));
        }
    }

    template <typename Change>
    void configure(Change change)
    {
        BusyGuard guard(busy);
        if (phase == Phase::Waiting)
        {
            throw std::runtime_error("the solver has an outstanding request");
        }
        change(native);
    }

    template <typename Initialize>
    void restart(Initialize initialize)
    {
        BusyGuard guard(busy);
        initialize(native);
        phase = Phase::Ready;
    }

    template <typename Initialize>
    bool restart_if(Initialize initialize)
    {
        BusyGuard guard(busy);
        if (phase == Phase::Waiting)
        {
            throw std::runtime_error("the solver has an outstanding request");
        }
        if (!initialize(native))
        {
            return false;
        }
        phase = Phase::Ready;
        return true;
    }

    // Called between native steps, including from a Ruby callback.
    template <typename Action>
    void notify(Action action)
    {
        if (phase == Phase::Waiting)
        {
            action(native);
        }
    }

    template <typename Predicate>
    const NativeState &snapshot(Predicate allowed_request) const
    {
        if (phase == Phase::Finished || (phase == Phase::Waiting && allowed_request(native)))
        {
            return native;
        }
        throw std::runtime_error("results are available at a progress notification or after completion");
    }

    const NativeState &completed() const
    {
        if (busy || phase != Phase::Finished)
        {
            throw std::runtime_error("results require a completed solver state");
        }
        return native;
    }

    template <typename Reader>
    auto read_completed(Reader read)
    {
        BusyGuard guard(busy);
        if (phase != Phase::Finished)
        {
            throw std::runtime_error("results require a completed solver state");
        }
        return read(native);
    }

private:
    enum class Phase { Ready, Waiting, Finished, Failed };

    struct BusyGuard
    {
        explicit BusyGuard(bool &busy) : active(busy)
        {
            if (active)
            {
                throw std::runtime_error("this solver state is already active");
            }
            active = true;
        }
        ~BusyGuard() { active = false; }
        bool &active;
    };

    Rice::Object step(Rice::Object reply)
    {
        if (phase == Phase::Failed)
        {
            throw std::runtime_error("this solver state failed; create a new state");
        }
        if (phase == Phase::Waiting)
        {
            Protocol::reply(native, reply);
        }
        else if (!reply.is_nil())
        {
            throw std::invalid_argument("the solver has no outstanding request");
        }

        if (phase != Phase::Finished)
        {
            try
            {
                phase = Protocol::advance(native) ? Phase::Waiting : Phase::Finished;
            }
            catch (...)
            {
                phase = Phase::Failed;
                throw;
            }
        }
        if (phase == Phase::Waiting)
        {
            return Protocol::request(native);
        }
        return Rice::Object(Qnil);
    }

    NativeState native;
    Phase phase = Phase::Ready;
    bool busy = false;
};
}
