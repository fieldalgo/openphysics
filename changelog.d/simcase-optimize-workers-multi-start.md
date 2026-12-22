# Added

## English

- `simcase`: **parallel points and multi-start in `simcase.optimize`.**
  - **`optimize(spec, workers=N)` and `simcase optimize --workers N`** run SLSQP's gradient points in N worker processes. SciPy asks for all of a gradient's difference points at once; the pool runs them, and each is recorded when SciPy asks for it. So `optimization.json` is byte-identical with any number of workers, against a serial run at one BLAS thread.
  - **The pool** starts once per call and ends on any exception. Runs it made that the search never asked for (after a failed gradient point) are at most one gradient's points: not in the history or the budget, and counted as `unrecorded_runs`.
  - **Older SciPy.** This needs SciPy 1.16's SLSQP `workers` option; with an older SciPy the run warns once and runs serially.
  - **Multi-start.** A new spec key, `"starts": {"count": k, "seed": s}`, runs k searches: from the variables' start and from a seeded Latin hypercube. Each has its own `max_evaluations`, and the whole run is bounded by k × `max_evaluations`, which the result and the command line state.
  - **The multi-start result** is the best feasible point over all starts, a tie going to the lower start. With `workers`, the starts run in parallel, with the same report whatever their finishing order.
  - **Measured on 4 cores** (a 20,000-node slab): a 4-variable SLSQP target took 15.3 s serially and 9.6 s with 4 workers; 4 starts took 63.6 s and 21.9 s.
  - **Limit.** A serial run with a threaded BLAS can differ from a parallel one in the last bits, and then in its iterates. [Design optimization](docs/packages/simcase/optimization.md#worker-processes).

## 한국어

- `simcase`: **`simcase.optimize`의 병렬 점과 다중 시작.**
  - **`optimize(spec, workers=N)`와 `simcase optimize --workers N`**은 SLSQP의 기울기 점을 작업자 프로세스 N개에서 실행한다. SciPy는 기울기 하나의 차분 점을 한꺼번에 묻고, 풀이 그 점들을 실행하며, 각 점은 SciPy가 물을 때 기록된다. 그래서 `optimization.json`은 작업자 수와 상관없이, BLAS 스레드 하나로 돈 직렬 실행과 바이트 단위로 같다.
  - **풀**은 호출마다 한 번 뜨고 어떤 예외에서도 끝난다. 풀이 실행했지만 탐색이 묻지 않은 실행(실패한 기울기 점 뒤)은 많아야 기울기 하나의 점이다. 이력과 예산에 들어가지 않고 `unrecorded_runs`로 센다.
  - **오래된 SciPy.** SciPy 1.16의 SLSQP `workers` 옵션이 필요하고, 그보다 오래된 SciPy에서는 한 번 경고하고 직렬로 실행한다.
  - **다중 시작.** 새 spec 키 `"starts": {"count": k, "seed": s}`는 변수의 시작점과 시드로 뽑은 라틴 하이퍼큐브에서 탐색 k개를 실행한다. 시작마다 `max_evaluations`가 따로 있고, 전체 실행은 k × `max_evaluations`가 한도이며, 결과와 명령줄이 그것을 밝힌다.
  - **다중 시작의 결과**는 모든 시작을 통틀어 가장 좋은 실행 가능 점이고, 같으면 낮은 시작이 이긴다. `workers`가 있으면 시작들이 병렬로 돌며, 끝나는 순서와 상관없이 보고서가 같다.
  - **코어 4개에서 잰 값**(절점 20,000개 평판): 변수 4개 SLSQP 목표가 직렬로 15.3 s, 작업자 4개로 9.6 s 걸렸고, 시작 4개는 63.6 s와 21.9 s였다.
  - **한계.** 여러 스레드 BLAS로 돈 직렬 실행은 병렬 실행과 마지막 비트에서, 그리고 그 뒤 반복점에서 다를 수 있다. [설계 최적화](packages/simcase/optimization.md#작업자-프로세스).
