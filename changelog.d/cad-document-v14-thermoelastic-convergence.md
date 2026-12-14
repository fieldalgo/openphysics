# Changed

## English

- `simcase`: **CAD document version 14 corrects the convergence of the coupled thermo-elastic loop.** The factor by which each iterate reduces the error lies between the coupling number δ (uniaxial strain) and −3T₀αβ/ρc_ε (free expansion), depending on how the body is restrained; it is small for metals but −0.9 for the synthetic material of case R8, so a strongly coupled material takes a relaxation near 1/(1 + 3T₀αβ/ρc_ε). The relaxation applies to the temperature at which the structure is solved, and the record keeps T*, its sources and the last relaxed structure.

## 한국어

- `simcase`: **CAD 문서 버전 14가 연성 열탄성 반복의 수렴을 바로잡습니다.** 반복마다 오차가 줄어드는 인자는 바디를 잡은 방식에 따라 연성 수 δ(일축 변형)와 −3T₀αβ/ρc_ε(자유 팽창) 사이에 있습니다. 금속에서는 작지만 사례 R8의 합성 재료에서는 −0.9이므로, 강하게 연성된 재료는 1/(1 + 3T₀αβ/ρc_ε) 가까운 완화를 씁니다. 완화는 구조를 푸는 온도에 적용하며, 기록은 T*와 그 열원, 마지막 완화 구조를 담습니다.
