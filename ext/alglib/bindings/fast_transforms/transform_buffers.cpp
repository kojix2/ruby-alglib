#include "bindings.hpp"
#include "fast_transforms/transform_support.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace fast_transforms;

template <typename Vector>
void define_buffer(Module raw, const char *name)
{
    using Buffer = TransformBuffer<Vector>;
    define_class_under<Buffer>(raw, name)
        .define_constructor(Constructor<Buffer>())
        .define_method("length", &Buffer::length)
        .define_method("capacity", &Buffer::capacity)
        .define_method("to_a", &Buffer::to_a);
}
}

void bind_transform_buffers(Module raw)
{
    define_buffer<RealVector>(raw, "RealTransformBuffer");
    define_buffer<ComplexVector>(raw, "ComplexTransformBuffer");
}
}
