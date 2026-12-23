# Fixed

## English

- `simcase material` reads only the cell's tensors from `fields.npz` and checks their size first: a file that lies about its size is refused instead of filling the memory. [Use the result as a material](docs/packages/simcase/homogenization.md#use-the-result-as-a-material).

## 한국어

- `simcase material`은 `fields.npz`에서 셀의 텐서만, 크기를 먼저 확인하고 읽습니다. 크기를 속인 파일은 메모리를 채우지 않고 거부합니다. [결과를 재료로 쓰기](packages/simcase/homogenization.md#결과를-재료로-쓰기).
