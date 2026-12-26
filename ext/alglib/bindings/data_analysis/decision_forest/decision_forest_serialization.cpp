#include "data_analysis/decision_forest/decision_forest.hpp"
#include <cmath>
#include <limits>
#include <vector>

namespace ruby_alglib
{
namespace
{
using alglib::ae_int_t;
using alglib_impl::decisionforest;

[[noreturn]] void invalid_forest()
{
    throw std::invalid_argument("invalid serialized decision forest");
}

ae_int_t read_index(double value, ae_int_t maximum)
{
    if (!(value >= 0 && static_cast<long double>(value) <= static_cast<long double>(maximum) &&
          value == std::floor(value)))
    {
        invalid_forest();
    }
    return static_cast<ae_int_t>(value);
}

ae_int_t read_unsigned(const decisionforest &state, ae_int_t &offset, ae_int_t limit)
{
    ae_int_t value = 0;
    ae_int_t weight = 1;
    constexpr auto maximum = std::numeric_limits<ae_int_t>::max();
    while (offset < limit)
    {
        const auto byte = state.trees8.ptr.p_ubyte[offset++];
        const auto digit = byte % 128;
        if (digit > (maximum - value) / weight)
        {
            invalid_forest();
        }
        value += digit * weight;
        if (byte < 128)
        {
            return value;
        }
        if (weight > maximum / 128)
        {
            invalid_forest();
        }
        weight *= 128;
    }
    invalid_forest();
}

struct Node
{
    ae_int_t left;
    ae_int_t right;
};

Node read_plain_node(const decisionforest &state, ae_int_t root, ae_int_t offset, ae_int_t end)
{
    const auto *tree = state.trees.ptr.p_double;
    if (end - offset < 2 || !std::isfinite(tree[offset + 1]))
    {
        invalid_forest();
    }
    if (tree[offset] == -1)
    {
        if (state.nclasses > 1)
        {
            read_index(tree[offset + 1], state.nclasses - 1);
        }
        return {offset + 2, offset + 2};
    }
    if (end - offset < 3)
    {
        invalid_forest();
    }
    read_index(tree[offset], state.nvars - 1);
    return {offset + 3, root + read_index(tree[offset + 2], end - root)};
}

Node read_compressed_node(const decisionforest &state, ae_int_t offset, ae_int_t end)
{
    const auto variable = read_unsigned(state, offset, end);
    const auto leaf = 2 * state.nvars;
    const auto float_bytes = state.usemantissa8 ? 2 : 3;
    if (variable == leaf && state.nclasses > 1)
    {
        if (read_unsigned(state, offset, end) >= state.nclasses)
        {
            invalid_forest();
        }
        return {offset, offset};
    }
    if (variable > leaf || end - offset < float_bytes)
    {
        invalid_forest();
    }
    offset += float_bytes;
    if (variable == leaf)
    {
        return {offset, offset};
    }
    const auto jump = read_unsigned(state, offset, end);
    if (jump <= 0 || jump >= end - offset)
    {
        invalid_forest();
    }
    return {offset, offset + jump};
}

void validate_trees(const decisionforest &state)
{
    constexpr auto limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));
    const bool compressed = state.forestformat == 1;
    const auto size = compressed ? state.trees8.cnt : state.bufsize;
    if (state.nvars < 0 || state.nvars > limit || state.nclasses < 1 || state.nclasses > limit ||
        state.ntrees < 1 || state.ntrees > size / 3 || (!compressed && size > state.trees.cnt))
    {
        invalid_forest();
    }

    std::vector<std::pair<ae_int_t, ae_int_t>> pending;
    ae_int_t offset = 0;
    for (ae_int_t i = 0; i < state.ntrees; ++i)
    {
        if (offset >= size)
        {
            invalid_forest();
        }
        const auto root = offset;
        const auto length = compressed ? read_unsigned(state, offset, size)
                                       : read_index(state.trees.ptr.p_double[offset++], size - root) - 1;
        if (length <= 0 || length > size - offset)
        {
            invalid_forest();
        }
        pending.emplace_back(offset, offset + length);
        offset += length;

        while (!pending.empty())
        {
            const auto [begin, end] = pending.back();
            pending.pop_back();
            const auto node = compressed ? read_compressed_node(state, begin, end)
                                         : read_plain_node(state, root, begin, end);
            if (node.left == node.right && node.left == end)
            {
                continue;
            }
            if (node.left >= node.right || node.right >= end)
            {
                invalid_forest();
            }
            pending.emplace_back(node.right, end);
            pending.emplace_back(node.left, node.right);
        }
    }
    if (offset != size)
    {
        invalid_forest();
    }
}
}

std::string serialize_decision_forest(const DecisionForest &model)
{
    std::string result;
    alglib::dfserialize(*model.native, result);
    return result;
}

DecisionForest unserialize_decision_forest(const std::string &text)
{
    DecisionForest model;
    alglib::dfunserialize(text, *model.native);
    validate_trees(*model.native->c_ptr());
    return model;
}
}
