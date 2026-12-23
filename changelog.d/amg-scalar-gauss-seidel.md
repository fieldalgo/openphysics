# Changed

## English

- `galerkin`: **the iterative 3D magnetostatic solve (`solver="hx-pcg"`) takes less than half the time, with the same bits.** A solve of 852,650 unknowns went from 373 to 165 s on one thread. Two thirds of it was one smoother: PyAMG keeps the coarser levels of a scalar problem in 1 x 1 blocks, whose Gauss-Seidel kernel is about ten times slower than the plain one. The plain kernel is now used, with the same roundings. The iterative eddy-current solve and the steady 3D heat solve with `preconditioner="amg"` use it too; the latter's iteration at 1,248,048 unknowns went from 24 to 19 s ([details](docs/packages/galerkin/magnetostatics_3d.md#iterative-solve-hx-pcg)).

## 한국어

- `galerkin`: **3D 정자기의 반복 풀이(`solver="hx-pcg"`)가 비트는 그대로이면서 절반보다 짧은 시간에 끝납니다.** 미지수 852,650개의 풀이가 한 스레드에서 373초에서 165초로 줄었습니다. 시간의 3분의 2가 평활 하나였습니다. PyAMG는 스칼라 문제의 거친 단계를 1 x 1 블록으로 두는데, 그 Gauss-Seidel 커널이 보통 커널보다 약 열 배 느립니다. 이제 같은 반올림으로 보통 커널을 씁니다. 와전류의 반복 풀이와 `preconditioner="amg"`를 쓰는 3D 정상 열 풀이도 그렇습니다. 뒤의 것은 미지수 1,248,048개의 반복이 24초에서 19초로 줄었습니다([자세히](packages/galerkin/magnetostatics_3d.md#반복-풀이-hx-pcg)).
