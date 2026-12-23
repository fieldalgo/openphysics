# Fixed

## English

- `simcase` Studio: **an order 2 estimate counts the factorization that the referee allows.** Since the factor guard also takes the referee's count of the factor's entries (`cad_fill.check`), an order 2 structure whose compact model is over the memory limit can still be factored, and the estimate left that memory out. An imported part of 215,313 unknowns factored at 1,742 MB against an estimate of 893 MB. The factorization's term in `memory_mb` and the advice is now its model at most the limit, which is a true upper bound because the run factors only where its check fits. The structure's path is open for every order 2 structure, so the estimate gives `memory_iterative_mb` and `memory_factor_mb`; for a large mesh the second equals the limit and means "up to the limit". The term never exceeds the limit, so no run is refused that was not before. This is checked on every measured order 2 run and factorization, at limits from 1,000 to 16,384 MB. [CAD support](docs/packages/simcase/cad_support.md).

## 한국어

- `simcase` Studio: **2차 추정이 심판이 허용하는 분해를 셉니다.** 분해 가드가 심판의 인자 항목 수(`cad_fill.check`)도 쓰게 된 뒤로, 조밀한 모형이 메모리 한도를 넘는 2차 구조도 분해될 수 있는데 추정은 그 메모리를 빼 왔습니다. 미지수 215,313개의 가져온 부품은 추정 893 MB에 대해 1,742 MB로 분해되었습니다. 이제 `memory_mb`와 안내값의 분해 항은 모형이되 한도를 넘지 않습니다. 실행은 검사가 들어갈 때만 분해하므로 이것이 참인 상한입니다. 모든 2차 구조에서 경로가 열려 있으므로 추정은 `memory_iterative_mb`와 `memory_factor_mb`를 주고, 큰 메시에서 뒤의 값은 한도와 같으며 «한도까지»라는 뜻입니다. 이 항은 한도를 넘지 않으므로 전에 거부되지 않던 실행이 거부되는 일은 없습니다. 잰 2차 실행과 분해 전부에서 1,000~16,384 MB 한도로 확인했습니다. [CAD 지원](packages/simcase/cad_support.md).
