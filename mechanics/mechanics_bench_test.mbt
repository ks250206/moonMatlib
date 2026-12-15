///|
fn make_tensile_bench_curve(
  n_elastic : Int32,
  n_plastic : Int32,
  n_neck : Int32,
) -> @mechanics.StressStrainCurve {
  let e_mpa = 210000.0
  let k_mpa = 900.0
  let n_exp = 0.22
  let eps_join = @math.pow(k_mpa / e_mpa, 1.0 / (1.0 - n_exp))
  let eps_e_uts = @math.exp(n_exp) - 1.0
  let uts_expected = k_mpa * @math.pow(n_exp, n_exp) / @math.exp(n_exp)
  let total = n_elastic + n_plastic + n_neck
  let strain : Array[Double] = Array(capacity=total)
  let stress : Array[Double] = Array(capacity=total)
  for i = 0; i < n_elastic; i = i + 1 {
    let eps = eps_join * i.to_double() / (n_elastic - 1).to_double()
    strain.push(eps)
    stress.push(e_mpa * eps)
  }
  for i = 1; i <= n_plastic; i = i + 1 {
    let eps_e = eps_join +
      (eps_e_uts - eps_join) * i.to_double() / n_plastic.to_double()
    let eps_t = @math.ln(1.0 + eps_e)
    let sig_t = k_mpa * @math.pow(eps_t, n_exp)
    strain.push(eps_e)
    stress.push(sig_t / (1.0 + eps_e))
  }
  for i = 1; i <= n_neck; i = i + 1 {
    let frac = i.to_double() / n_neck.to_double()
    let eps_e = eps_e_uts + (0.32 - eps_e_uts) * frac
    let sig_e = uts_expected * (1.0 - 0.15 * frac * frac)
    strain.push(eps_e)
    stress.push(sig_e)
  }
  @mechanics.StressStrainCurve::new(strain, stress) catch {
    _ => abort("make_tensile_bench_curve")
  }
}

///|
test "bench: analyze_tensile auto_fit_elastic_region 2000-pt" (b : @bench.T) {
  let curve = make_tensile_bench_curve(800, 1000, 200)
  b.bench(fn() {
    b.keep(@mechanics.analyze_tensile(curve) catch { _ => abort("tensile") })
  })
}

///|
test "bench: young_extrema_gpa cubic Si" (b : @bench.T) {
  let si = @mechanics.ElasticTensor::cubic(165.7, 63.9, 79.6)
  b.bench(fn() {
    b.keep(si.young_extrema_gpa() catch { _ => abort("young_extrema_gpa") })
  })
}

///|
test "bench: young_extrema_gpa triclinic" (b : @bench.T) {
  let mat : Array[Array[Double]] = [
    [220.0, 65.0, 60.0, 8.0, -5.0, 10.0],
    [65.0, 195.0, 58.0, -6.0, 4.0, 7.0],
    [60.0, 58.0, 240.0, 5.0, 9.0, -4.0],
    [8.0, -6.0, 5.0, 72.0, 3.0, -2.0],
    [-5.0, 4.0, 9.0, 3.0, 68.0, 4.0],
    [10.0, 7.0, -4.0, -2.0, 4.0, 75.0],
  ]
  let tri = @mechanics.ElasticTensor::from_matrix(mat) catch {
    _ => abort("from_matrix")
  }
  b.bench(fn() {
    b.keep(tri.young_extrema_gpa() catch { _ => abort("young_extrema_gpa") })
  })
}
