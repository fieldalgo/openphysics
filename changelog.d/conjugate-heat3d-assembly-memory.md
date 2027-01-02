# Changed

## English

- `solve_conjugate_heat_3d` assembles its matrix in smaller blocks of elements, with the same bytes in the answer and up to 430 MiB less memory: a water-cooled conductor takes 550 MiB at its peak in place of 790 MiB.

## 한국어

- `solve_conjugate_heat_3d`가 행렬을 더 작은 요소 묶음으로 조립합니다. 답은 바이트까지 같고 메모리는 430 MiB까지 덜 씁니다. 물로 식힌 도체의 최대 메모리가 790 MiB에서 550 MiB가 됩니다.
