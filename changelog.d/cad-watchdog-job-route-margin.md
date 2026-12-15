# Fixed

## English

- Tests: **the job-route watchdog test runs its 10 mm electric cube at a 640 MB limit instead of 800 MB, so that the watchdog refuses it well inside the factorization again.** Since the electric sub-mesh is built with array operations, the solve's resident peak is about 800 MB (798 to 812 MB measured, about 930 MB before). That peak is reached only in short allocation spikes (11 to 35 ms) on a factorization that otherwise rises to about 675 MB. At 800 MB only a spike crossed the 760 MB threshold, so a run whose 20 ms watchdog polls missed it finished instead of being refused (once on main in CI, once in six local runs). At 640 MB the threshold is 608 MB, and the solve stays above it for the last 2.7 to 3.1 s of the factorization, so the refusal no longer depends on a poll landing in a spike. The test still requires a refusal for memory by the watchdog with no record and a peak past the threshold; only the limit and the docstring's figures change.

## 한국어

- 시험: **job route watchdog 시험이 10 mm 전기 정육면체를 800 MB 대신 640 MB 한도로 풀어, watchdog이 다시 인수분해 한가운데에서 거부합니다.** 전기 하위 메시를 배열 연산으로 만든 뒤로 풀이의 상주 최고가 약 800 MB입니다(측정 798–812 MB, 이전 약 930 MB). 이 최고는 인수분해 중의 짧은 할당 급등(11–35 ms)에서만 나오고, 그 밖에는 약 675 MB까지 오릅니다. 800 MB 한도에서는 급등만 문턱 760 MB를 넘었기 때문에, 20 ms watchdog 폴링이 급등을 놓친 실행은 거부되지 않고 끝났습니다(main의 CI에서 1회, 로컬 6회 중 1회). 640 MB 한도의 문턱은 608 MB이며, 풀이는 인수분해의 마지막 2.7–3.1 s 동안 계속 그 위에 있습니다. 그래서 거부가 더 이상 폴링이 급등에 걸리는지에 달려 있지 않습니다. 시험은 그대로 메모리 사유의 watchdog 거부, record 없음, 문턱을 넘은 최고를 요구합니다. 바뀐 것은 한도와 docstring의 수치뿐입니다.
