# Fixed

## English

- `simcase`: **An element size beyond the picometre grid is refused instead of raising `TypeError`.** A size such as `"1e300 um"` or `"9223372036854775808 pm"` on `mesh.element_size`, on a mesh control, on a feature or on the background of a version 1 geometry is `E-DOMAIN` at its own path ("… is outside the int64 picometre grid (about +-9.2e6 m)."), and an input of more than 40 characters is shown by its first 40 and its length. The 3D routes of Studio answer that refusal where they answered 500. A 3D document whose `mesh.element_size` is beyond the grid is still read by `Document.from_dict`; the mesh estimate, the mesh and the run refuse it.
- `simcase`: **The triangle estimate of a 2D document refuses an extreme element size instead of raising.** A `mesh.element_size`, a shape's `element_size` or a mesh control's whose square is beyond a double (above about 1.34e154 m) raised `OverflowError` out of `Document.from_dict`; it is `E-DOMAIN` at its own path ("… is too large for the element count to be estimated"). A size whose square is 0.0 (below about 1e-162 m) raised `ZeroDivisionError`; it is the `E-MESH-ESTIMATE` with an infinite count that `"1e-161 m"` already got.

## 한국어

- `simcase`: **피코미터 격자를 벗어난 요소 크기는 `TypeError`를 내지 않고 거부됩니다.** 버전 1 지오메트리의 `mesh.element_size`, 메시 컨트롤, 피처, 배경에 `"1e300 um"`나 `"9223372036854775808 pm"` 같은 크기를 쓰면 그 값의 경로에서 `E-DOMAIN`으로 거부되고("… is outside the int64 picometre grid (about +-9.2e6 m)."), 40자를 넘는 입력은 앞 40자와 길이로만 보여 줍니다. Studio의 3D 경로는 500 대신 그 거부를 답합니다. `mesh.element_size`가 격자를 벗어난 3D 문서는 `Document.from_dict`가 여전히 읽으며, 메시 추정·메시·실행이 거부합니다.
- `simcase`: **2D 문서의 삼각형 추정은 극단적인 요소 크기에서 예외를 내지 않고 거부합니다.** 제곱이 double을 넘는(약 1.34e154 m 초과) `mesh.element_size`, 도형의 `element_size`, 메시 컨트롤의 크기는 `Document.from_dict`에서 `OverflowError`를 냈는데, 이제 그 값의 경로에서 `E-DOMAIN`입니다("… is too large for the element count to be estimated"). 제곱이 0.0인(약 1e-162 m 미만) 크기는 `ZeroDivisionError`를 냈는데, 이제 `"1e-161 m"`가 이미 받던 무한 개수의 `E-MESH-ESTIMATE`입니다.
