# Fixed

## English

- Tests: **meshio's readings of the VTU fixtures are stored values, so the comparison holds on Python 3.13.13 and 3.14.4 or later.** From those releases (CPython gh-145264), the base64 decoder no longer stops at the first padded quad. meshio 5.3.5 decodes each array of a file's AppendedData section through to the section's end, so it can no longer read those files. meshio's readings of all seven fixtures are now stored values made on CPython 3.12 by a tracked generator with hash-pinned requirements. simcase's `read_vtu` is checked against them exactly on every Python. meshio is still read live for the fixtures without an AppendedData section. `read_vtu` itself was not affected: it decodes each array's base64 strictly and alone, and reads the same arrays bit for bit on Python 3.12, 3.13 and 3.14. [simcase overview](docs/packages/simcase/overview.md).

## 한국어

- 시험: **VTU 고정 파일의 meshio 판독값을 저장값으로 바꿔, Python 3.13.13·3.14.4 이후에서도 대조가 성립합니다.** 그 릴리스부터(CPython gh-145264) base64 디코더는 첫 패딩 묶음에서 멈추지 않습니다. meshio 5.3.5는 AppendedData 구역의 각 배열을 구역 끝까지 디코딩하므로 그런 파일을 더는 읽지 못합니다. 이제 일곱 고정 파일 모두의 meshio 판독값은, 해시로 고정한 요구 사항을 둔 추적 생성기가 CPython 3.12에서 만든 저장값이며, simcase의 `read_vtu`를 모든 Python에서 그 값과 정확히 대조합니다. AppendedData 구역이 없는 고정 파일은 여전히 meshio로 직접 읽습니다. `read_vtu`는 영향을 받지 않았습니다. 각 배열의 base64를 따로 엄격하게 디코딩하며, Python 3.12·3.13·3.14에서 같은 배열을 비트까지 똑같이 읽습니다. [simcase 개요](packages/simcase/overview.md).
