# frozen_string_literal: true

require_relative '../test_helper'

class XDebugTest < Test::Unit::TestCase
  RAW = Alglib::Raw

  def test_vectors_support_all_four_scalar_types
    samples = {
      b: [[true, false, true], 2, [false, true, false], [true, false, true, false, true]],
      i: [[1, -3, 4], 2, [-1, 3, -4], [0, 0, 2, 0, 4]],
      r: [[1.5, -3.5, 4], 2.0, [-1.5, 3.5, -4.0], [0.0, 0.0, 0.5, 0.0, 1.0]],
      c: [[1 + 2i, -3i, 4], 5 - 1i, [-1 - 2i, 3i, -4], [0, 0, 0.5 + 0.25i, 0, 1 + 0.5i]]
    }
    samples.each do |type, (values, sum, changed, generated)|
      prefix = "xdebug#{type}1"
      assert_equal sum, RAW.public_send(prefix + (type == :b ? 'count' : 'sum'), values)
      assert_equal sum, RAW.xdebugr1internalcopyandsum(values) if type == :r
      assert_equal generated, RAW.public_send(prefix + 'outeven', 5)
      vector = values.dup
      assert_same vector, RAW.public_send(prefix + (type == :b ? 'not' : 'neg'), vector)
      assert_equal changed, vector
      assert_same vector, RAW.public_send(prefix + 'appendcopy', vector)
      assert_equal changed * 2, vector
    end
    assert_equal [], RAW.xdebugi1outeven(0)
    assert_raise(ArgumentError) { RAW.xdebugr1outeven(-1) }
  end

  def test_matrices_handle_non_square_data_and_generate_sine_samples
    angles = [[0, 5, 10], [3, 8, 13]]
    sine = angles.map { |row| row.map { |value| Math.sin(value) } }
    samples = {
      b: [[[true, true, false], [false, true, false]], 3, sine.map { |row| row.map(&:positive?) }],
      i: [[[1, 2, -3], [4, 5, 6]], 15, sine.map { |row| row.map { |value| value <=> 0 } }],
      r: [[[1.5, 2, -3], [4, 5, 6]], 15.5, sine],
      c: [[[1 + 2i, 2, -3i], [4, 5i, 6]], 13 + 4i,
          angles.map { |row| row.map { |angle| Complex(Math.sin(angle), Math.cos(angle)) } }]
    }
    samples.each do |type, (values, sum, generated)|
      prefix = "xdebug#{type}2"
      assert_equal sum, RAW.public_send(prefix + (type == :b ? 'count' : 'sum'), values)
      assert_equal sum, RAW.xdebugr2internalcopyandsum(values) if type == :r
      actual = RAW.public_send(prefix + (type == :c ? 'outsincos' : 'outsin'), 2, 3)
      if %i[r c].include?(type)
        generated.flatten.zip(actual.flatten).each do |expected, value|
          assert_in_delta 0, (expected - value).abs, 1e-12
        end
      else
        assert_equal generated, actual
      end
      matrix = values.map(&:dup)
      changed = values.map { |row| row.map { |value| type == :b ? !value : -value } }
      assert_same matrix, RAW.public_send(prefix + (type == :b ? 'not' : 'neg'), matrix)
      assert_equal changed, matrix
      assert_same matrix, RAW.public_send(prefix + 'transpose', matrix)
      assert_equal changed.transpose, matrix
    end
  end

  def test_masked_product_selects_only_the_requested_rectangle
    a = [[1, 2, 99], [3, 4, 99], [99, 99, 99]]
    b = [[5, 6, 99], [7, 8, 99], [99, 99, 99]]
    mask = [[true, false, nil], [false, true, nil], [nil, nil, nil]]

    assert_equal 42.0, RAW.xdebugmaskedbiasedproductsum(2, 2, a, b, mask)
    assert_raise(ArgumentError) { RAW.xdebugmaskedbiasedproductsum(4, 2, a, b, mask) }
    assert_raise(ArgumentError) { RAW.xdebugmaskedbiasedproductsum(2, 3, a, b, mask) }
  end

  def test_record_initialization_update_and_attribute_changes
    record = RAW.xdebuginitrecord1
    assert_kind_of RAW::XDebugRecord1, record
    assert_equal [1, 1 + 1i, [2.0, 3.0]], [record.i, record.c, record.a]
    RAW.xdebugupdaterecord1(record)
    assert_equal [2, 3 + 4i, [2.0, 3.0, 6.0]], [record.i, record.c, record.a]

    record.i = 10
    record.c = 1 - 2i
    record.a = [0, 1, 2, 3]
    returned_array = record.a
    returned_array[-1] = 100
    RAW.xdebugupdaterecord1(record)
    assert_equal [11, 3 + 1i, [0.0, 1.0, 2.0, 3.0, 6.0]], [record.i, record.c, record.a]
    record.a = []
    assert_raise(ArgumentError) { RAW.xdebugupdaterecord1(record) }
  end

  def test_invalid_mutations_leave_inputs_intact
    limit = 1 << ([0].pack('j').bytesize * 8 - 1)
    invalid_integers = [[1, -limit]]
    invalid_booleans = [true, nil]

    assert_raise(RangeError) { RAW.xdebugi1sum([limit - 1, 1]) }
    assert_raise(RangeError) { RAW.xdebugi2neg(invalid_integers) }
    assert_equal [[1, -limit]], invalid_integers
    assert_raise(ArgumentError) { RAW.xdebugb1not(invalid_booleans) }
    assert_equal [true, nil], invalid_booleans
    assert_raise(FrozenError) { RAW.xdebugr2transpose([[1.0]].freeze) }
    assert_raise(ArgumentError) { RAW.xdebugb2count([[true, false], [true]]) }
  end

  def test_generated_arrays_check_native_storage_size
    bits = [0].pack('j').bytesize * 8
    assert_raise(RangeError) { RAW.xdebugc1outeven(1 << (bits - 2)) }
    assert_raise(RangeError) { RAW.xdebugc2outsincos(1 << (bits / 2 - 2), 1 << (bits / 2 - 2)) }
  end
end
