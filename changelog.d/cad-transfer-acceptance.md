# Added

## English

- `simcase`: **acceptance cases for studies on different meshes and field transfer (CAD version 15), registered before implementation.** The corpus `tests/simcase/cad_transfer_cases.json` holds TR1 to TR9, with TR3 as TR3a and TR3b. They cover a linear and a smooth temperature interpolated to another mesh, uniform and non-uniform Joule densities projected conservatively, a coupled thermo-elastic plate and a coupled Joule bar across meshes, nodes outside the source mesh (accepted within the limit, and a fault-injected refusal), version 15 documents without meshes, and a diverging loop. Each case names its refinement scheme, its references (closed forms, scikit-fem 12.0.2, an exact intersection integral with scipy) and the systems it runs on. Every order bound is three quarters of the order the contract expects. Gaps in the contract text are listed beside the cases. [Field transfer acceptance](docs/packages/simcase/cad_transfer_acceptance.md).

## 한국어

- `simcase`: **스터디별 메시와 장 전달(CAD 버전 15)의 수용 사례를 구현 전에 등록했습니다.** 모음 `tests/simcase/cad_transfer_cases.json`은 TR1–TR9(TR3은 TR3a와 TR3b)를 담습니다. 다루는 것은 다른 메시로 보간하는 선형·매끄러운 온도, 보존 투영하는 균일·비균일 Joule 밀도, 메시를 건너는 연성 열탄성 판과 연성 Joule 막대, 원천 메시 밖의 절점(한도 안이면 받아들이고, 결함 주입으로는 거부), 메시 없는 버전 15 문서, 발산하는 루프입니다. 사례마다 세분 방식, 기준(닫힌 꼴, scikit-fem 12.0.2, scipy로 정확한 교집합 적분), 실행 시스템을 적습니다. 차수 하한은 모두 계약이 기대하는 차수의 4분의 3입니다. 계약 글의 빈틈은 사례 곁에 적었습니다. [장 전달 수용 기준](packages/simcase/cad_transfer_acceptance.md).
