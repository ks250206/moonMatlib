///|
fn reg_bytes(a : Array[Int32]) -> Bytes {
  Bytes::from_array(a.map(fn(x) { x.to_byte() }))
}

///|
/// 6x4 8-bit grayscale little-endian TIFF with a single uncompressed strip and the given
/// RowsPerStrip (u32) value and strip payload.
fn reg_tiff(rows_per_strip : Array[Int32], pixels : Array[Int32]) -> Bytes {
  let header = [
    73, 73, 42, 0, 8, 0, 0, 0, 9, 0, 0, 1, 4, 0, 1, 0, 0, 0, 6, 0, 0, 0, 1, 1, 4,
    0, 1, 0, 0, 0, 4, 0, 0, 0, 2, 1, 3, 0, 1, 0, 0, 0, 8, 0, 0, 0, 3, 1, 3, 0, 1,
    0, 0, 0, 1, 0, 0, 0, 6, 1, 3, 0, 1, 0, 0, 0, 1, 0, 0, 0, 17, 1, 4, 0, 1, 0, 0,
    0, 122, 0, 0, 0, 21, 1, 3, 0, 1, 0, 0, 0, 1, 0, 0, 0, 22, 1, 4, 0, 1, 0, 0, 0,
  ]
  let out = header.copy()
  for v in rows_per_strip {
    out.push(v)
  }
  for v in [23, 1, 4, 0, 1, 0, 0, 0, pixels.length(), 0, 0, 0, 0, 0, 0, 0] {
    out.push(v)
  }
  for v in pixels {
    out.push(v)
  }
  reg_bytes(out)
}

///|
test "TIFF RowsPerStrip = 2^32-1 (single strip) decodes" {
  let pixels = Array::makei(24, fn(i) { i * 10 })
  let img = @sem.SemImage::from_image_bytes(
    reg_tiff([255, 255, 255, 255], pixels),
  )
  assert_eq(img.nx, 6)
  assert_eq(img.ny, 4)
  assert_true(img.data[1] > img.data[0])
}

///|
test "TIFF whose strips cover fewer rows than ImageLength raises DecodeFailed" {
  // RowsPerStrip = 2 but only one strip (12 bytes) for a 4-row image.
  let bad = reg_tiff([2, 0, 0, 0], Array::makei(12, fn(i) { i * 10 }))
  let ok = try {
    let _ = @sem.SemImage::from_image_bytes(bad)
    false
  } catch {
    @sem.DecodeFailed(_) => true
    _ => false
  }
  assert_true(ok)
}

///|
test "Otsu threshold of a uniform image selects no foreground" {
  let img = @sem.SemImage::new(8, 8, Array::make(64, 0.2))
  let m = @sem.threshold_binary(img, @sem.otsu_threshold(img))
  assert_true(m.data.iter().all(fn(b) { !b }))
}
