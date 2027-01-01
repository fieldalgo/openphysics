# Fixed

## English

- `simcase.optimize`: **an SLSQP search gives the same digits with any number of BLAS threads.** SLSQP's own small matrices rounded with the number of threads that was set, so a serial run from a Python program with a threaded BLAS parted in the last digits from a run with `workers`, and its later iterates with it. The optimizer's own arithmetic now uses one thread where SciPy brings OpenBLAS; the model's runs keep the threads that are set, and take the same time. Answers at one thread, which is how `simcase optimize` starts, are unchanged to the byte. A large model's own solve can still round differently with more threads. [Optimization guide](docs/packages/simcase/optimization.md).

## 한국어

- `simcase.optimize`: **SLSQP 탐색이 BLAS 스레드 수와 상관없이 같은 숫자를 줍니다.** SLSQP 자신의 작은 행렬이 정한 스레드 수에 따라 다르게 반올림되어, 여러 스레드 BLAS를 쓰는 Python 프로그램의 직렬 실행이 `workers`를 쓴 실행과 마지막 자리에서 갈라지고 뒤의 반복점도 달라졌습니다. 이제 SciPy가 OpenBLAS를 쓰는 곳에서 최적화기 자신의 산술은 한 스레드로 돌고, 모델의 실행은 정한 스레드를 그대로 쓰며 시간도 같습니다. `simcase optimize`가 시작하는 방식인 한 스레드에서의 답은 바이트까지 그대로입니다. 큰 모델 자신의 풀이는 스레드가 많으면 여전히 다르게 반올림될 수 있습니다. [최적화 안내](packages/simcase/optimization.md).
