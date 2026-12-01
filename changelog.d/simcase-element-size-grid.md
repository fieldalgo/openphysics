# Fixed

## English

- `simcase`: **An element size beyond the picometre grid is refused instead of raising `TypeError`.** A size such as `"1e300 um"` or `"9223372036854775808 pm"` on `mesh.element_size`, on a mesh control, on a feature or on the background of a version 1 geometry is `E-DOMAIN` at its own path ("… is outside the int64 picometre grid (about +-9.2e6 m)."), and an input of more than 40 characters is shown by its first 40 and its length. The 3D routes of Studio answer that refusal where they answered 500. A 3D document whose `mesh.element_size` is beyond the grid is still read by `Document.from_dict`; the mesh estimate, the mesh and the run refuse it.

## 한국어

- `simcase`: **피코미터 격자를 벗어난 요소 크기는 `TypeError`를 내지 않고 거부됩니다.** 버전 1 지오메트리의 `mesh.element_size`, 메시 컨트롤, 피처, 배경에 `"1e300 um"`나 `"9223372036854775808 pm"` 같은 크기를 쓰면 그 값의 경로에서 `E-DOMAIN`으로 거부되고("… is outside the int64 picometre grid (about +-9.2e6 m)."), 40자를 넘는 입력은 앞 40자와 길이로만 보여 줍니다. Studio의 3D 경로는 500 대신 그 거부를 답합니다. `mesh.element_size`가 격자를 벗어난 3D 문서는 `Document.from_dict`가 여전히 읽으며, 메시 추정·메시·실행이 거부합니다.
