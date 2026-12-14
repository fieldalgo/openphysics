# Fixed

## English

- `galerkin`: **`solve_piezoelectric` refuses an array electrode voltage with `ValueError`.** An electrode's `volts` given as an array (for example `np.array([0.0, 1.0])`, `[0.0]` or a `(1, 1)` array) used to escape as a bare NumPy `TypeError` from `float()`; it now raises `ValueError` naming the electrode and the shape, like the other scalar inputs. Text still raises `TypeError` (SI numbers only). [2D piezoelectricity](docs/packages/galerkin/piezoelectric.md).

## 한국어

- `galerkin`: **`solve_piezoelectric`이 배열 전극 전압을 `ValueError`로 거부합니다.** 전극의 `volts`를 배열(예: `np.array([0.0, 1.0])`, `[0.0]`, `(1, 1)` 배열)로 주면 `float()`에서 NumPy의 `TypeError`가 그대로 나왔는데, 이제 다른 스칼라 입력처럼 전극 이름과 모양을 밝힌 `ValueError`를 냅니다. 문자열은 여전히 `TypeError`(SI 숫자만)입니다. [2D 압전](packages/galerkin/piezoelectric.md).
