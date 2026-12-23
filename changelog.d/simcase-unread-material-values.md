# Fixed

## English

- `simcase`: **a material value that the solve does not read no longer ends a finished run with an error.** A `relative_permeability` or `refractive_index` in a `piezoelectric.static3d`, `.harmonic3d` or `.modes3d` document, or one of these, a `relative_permittivity` or a `source` in a `thermoelectric.steady3d` or `.transient3d` one, let the solve finish and then failed while the summary was written. So did a Sellmeier `refractive_index` in those two thermoelectric types, and in `joule.temperature2d` and `joule.transient3d`. The summary now keeps the value. Everything else in it is unchanged.

## 한국어

- `simcase`: **풀이가 읽지 않는 재료 값 때문에 다 끝난 실행이 오류로 끝나지 않습니다.** `piezoelectric.static3d`, `.harmonic3d`, `.modes3d` 문서의 `relative_permeability`나 `refractive_index`, 그리고 `thermoelectric.steady3d`, `.transient3d` 문서의 이 둘과 `relative_permittivity`, `source`는 풀이가 끝난 뒤 요약을 쓰다가 실패했습니다. 이 두 열전 종류와 `joule.temperature2d`, `joule.transient3d`에서는 Sellmeier `refractive_index`도 그랬습니다. 이제 요약에 그 값을 남깁니다. 요약의 나머지는 그대로입니다.
