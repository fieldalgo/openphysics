# Added

## English

- Studio CAD: **study runs of transient heat, steady electric conduction and Joule heating** (CAD document version 10, draft). A study run checks the document in the contract's order, meshes the model as the steady heat route does, solves on every body through simcase's public API and saves a `cad-transient-heat-v1`, `cad-electric-v1` or `cad-joule-v1` record: heat rates per face, condition, interface and body over every interval, terminal currents and potentials, Joule power, stored heat and the temperature and potential fields at the saved times. A body without an electrical conductivity insulates; current electrodes are not solved yet. A plate's resistance, two blocks in series and an insulated plate warming under current match their closed forms to 1e-9.

## 한국어

- Studio CAD: **과도 열전도·정상 전기전도·줄 발열 스터디 실행**(CAD 문서 버전 10 초안). 스터디 실행은 계약의 순서대로 문서를 검사하고, 정상 열 경로처럼 모델을 메시하고, simcase 공개 API로 모든 바디를 풀어 `cad-transient-heat-v1`, `cad-electric-v1`, `cad-joule-v1` 기록을 남깁니다. 기록에는 구간마다 면·조건·접촉면·바디의 열유량, 단자 전류와 전위, 줄 발열, 저장 열량, 저장 시각의 온도·전위 장이 들어갑니다. 전기전도도가 없는 바디는 절연체이고, 전류 전극은 아직 풀지 않습니다. 판의 저항, 직렬로 붙은 두 블록, 전류로 데워지는 단열 판이 닫힌 해와 1e-9 안에서 맞습니다.
