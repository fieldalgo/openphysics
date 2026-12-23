# Changed

## English

- `simcase`, Studio: **the commands start with one BLAS thread.** On a busy computer the threads of a sparse direct solve wait for each other: next to three other calculations on a 4-core Linux computer, a direct elasticity solve took 161–215 s with four threads and 24–26 s with one. `simcase`, `simcase-run`, `python -m simcase`, `simcase-studio`, `python -m simcase.studio` and `openphysics` now set one thread before NumPy is imported, and the processes they start inherit it. When `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS` or `VECLIB_MAXIMUM_THREADS` is already set, nothing changes. `import simcase` changes nothing; the new `simcase.limit_blas_threads()` does the same for a program of your own. On an idle computer a direct solve near the size limit is 20–40 % slower with one thread; `OPENBLAS_NUM_THREADS=4` brings the threads back. [Measurements](docs/guide/execution-paths.md#blas-threads).

## 한국어

- `simcase`, Studio: **명령이 BLAS 스레드 하나로 시작합니다.** 바쁜 컴퓨터에서는 희소 행렬 직접 풀이의 스레드들이 서로를 기다립니다. 4코어 Linux 컴퓨터에서 다른 계산 셋과 함께 돌린 탄성 직접 풀이가 네 스레드로 161~215초, 하나로 24~26초 걸렸습니다. 이제 `simcase`, `simcase-run`, `python -m simcase`, `simcase-studio`, `python -m simcase.studio`, `openphysics`는 NumPy를 읽기 전에 스레드를 하나로 정하고, 이들이 띄우는 프로세스가 물려받습니다. `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` 가운데 하나라도 이미 있으면 아무것도 바꾸지 않습니다. `import simcase`는 아무것도 바꾸지 않으며, 새 함수 `simcase.limit_blas_threads()`가 직접 쓴 프로그램에서 같은 일을 합니다. 한가한 컴퓨터에서 크기 한도에 가까운 직접 풀이는 스레드 하나일 때 20~40 % 느립니다. `OPENBLAS_NUM_THREADS=4`로 되돌릴 수 있습니다. [측정](guide/execution-paths.md#blas-스레드-수).
