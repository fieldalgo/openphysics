# Added

## English

- `galerkin`: **opt-in worker threads for the corner panel solves, with bit-identical results.** `OPENPHYSICS_GALERKIN_THREADS` (1–64 or `auto`; default 1, unchanged behaviour) runs independent pieces of the grounded and two-ground corner assembly on worker threads and combines them in the original order; WebAssembly builds and a refused thread run serially, and an invalid value is refused. Every result array is bit-for-bit the same at 1, 2, 4 and 8 threads (two and three levels, SIPI's four timing inputs). Measured on Linux (4 CPUs), median of three: at four threads the default solve takes 0.71–0.76 times the previous time (microstrip 5.16 → 3.77 s, coupled microstrip 14.11 → 10.78 s, grounded coplanar 27.27 → 19.44 s) with 1.50–1.80 times the peak memory; one thread is unchanged (1.00–1.01). The criteria committed beforehand, at most 0.6 times the time and 1.5 times the memory at four threads, were **not met**. [Worker threads](docs/packages/galerkin/panel_electrostatics.md#worker-threads).

## 한국어

- `galerkin`: **코너 패널 풀이의 옵트인 작업 스레드, 결과는 비트 동일.** `OPENPHYSICS_GALERKIN_THREADS`(1–64 또는 `auto`; 기본 1, 동작 불변)는 아래 접지·두 접지 코너 조립의 독립된 조각을 작업 스레드에서 계산하고 원래 순서로 합칩니다. WebAssembly 빌드와 스레드를 시작할 수 없을 때는 직렬로 계산하고, 잘못된 값은 거부합니다. 결과 배열은 1·2·4·8 스레드에서 모두 비트 단위로 같습니다(두 단계·세 단계, SIPI 시간 측정 입력 네 개). Linux(4 CPU) 세 번 중앙값: 네 스레드에서 기본 풀이가 이전 시간의 0.71–0.76배(microstrip 5.16 → 3.77초, 결합 microstrip 14.11 → 10.78초, 접지 coplanar 27.27 → 19.44초), 최대 메모리 1.50–1.80배이며, 한 스레드는 그대로입니다(1.00–1.01). 미리 커밋한 기준(네 스레드에서 시간 0.6배 이하, 메모리 1.5배 이하)은 **통과하지 못했습니다**. [작업 스레드](packages/galerkin/panel_electrostatics.md#작업-스레드).
