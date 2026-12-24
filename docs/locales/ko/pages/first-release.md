# 처음 나온 판에 무엇이 있나

[English](../../../first-release.md) | **한국어**

[문서 홈](index.md)

**판:** … · **날짜:** …

OpenPhysics는 유한요소법으로 물리 문제를 푸는 Python 도구입니다. 모델을 JSON 파일이나 Python으로 적고
자기 컴퓨터에서 실행합니다. 알파 판이므로 사용법이 바뀔 수 있습니다.

## 풀 수 있는 문제

[기능 표](capabilities.md)에 125개 항목이 있습니다. 항목마다 차원, 쓰는 방법, 검증 문서가 적혀 있습니다.

| 분야 | 항목 | 예 |
|---|---|---|
| 구조 | 49 | 응력, 진동, 좌굴, 접촉, 소성, 피로, 골조와 쉘 |
| 전자기 | 27 | 정전 용량, 자석, 와전류, 전동기, 도파관, 공진기 |
| 유체 | 21 | 층류, 자연 대류, 흙, 베어링, 유체와 구조의 상호작용 |
| 열 | 13 | 정상·과도 열전도, 복사, 흐름에 의한 냉각, 녹음 |
| 전기 전도와 줄 가열 | 6 | 전류, 자체 발열, 열전 소자 |
| 음향 | 4 | 음압, 공진, 소리와 구조 |
| 압전, 화학, 직접 쓰는 방정식 | 5 | 센서, 반응이 있는 확산, 약형식 |

이 가운데 83개는 JSON 문서로 실행할 수 있고, 나머지 42개는 Python으로만 씁니다. 브라우저에서 여는 로컬 화면인 Studio는 문서 유형 102개 가운데 49개를 실행합니다.

## 시작하는 법

Git과 Python 3.12 이상이 필요합니다. Linux나 macOS에서는 다음과 같이 합니다.

```sh
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
python -m simcase run examples/simcase/thermal_slab.json -o first_run
```

[처음 15분](getting-started/first-15-minutes.md)이 이 과정을 Windows까지 한 단계씩 설명하고 같은 모델을 Studio에서 엽니다.
그다음 [따라 하기 예제](getting-started/index.md) 19개 가운데 하나를 고르십시오.

## 답이 맞는지 확인한 방법

- **정확한 해와 더 촘촘한 메시.** 기능 표의 모든 항목이 검증을 적은 문서로 연결됩니다.
- **공개된 문제.** [검증 문제 모음](packages/galerkin/verification_collection.md)에 NAFEMS, TEAM 등의 문제 52개가 있습니다. 그중 44개는 스크립트 하나씩으로 직접 실행할 수 있습니다.
- **다른 프로그램.** 테스트 파일 145개가 교차 검증이고, 대부분 같은 메시에서 [독립된 도구](reference-comparisons.md)와 비교합니다. 이것은 코드를 확인할 뿐 메시의 정확도를 확인하지는 않습니다.
- **넘지 못한 한계도 남깁니다.** 검증 문서는 한계를 결과보다 먼저 적습니다. 지키지 못한 한계는 그 수와 함께 문서에 남습니다.

**실제 측정값**과 비교한 경우는 드뭅니다. 한 예는 [구리막을 올린 실리콘 띠의 휨](packages/galerkin/public_benchmarks.md#측정-사례-20-µm-구리막을-올린-실리콘-띠의-휨)이며, 측정값보다 3.1 % 작습니다.

## 알려진 한계

- **[기록된 항목 693개](validation/registered-not-met.md)**가 한계를 지키지 못했거나 판정할 수 없었습니다. 자기 문제를 먼저 여기서 찾아보십시오.
- **크기.** 모든 계산은 컴퓨터 한 대에서 돕니다. 3D 응력 문서는 [미지수 1,500,000개](packages/simcase/mechanics_thermoelastic3d.md#한계)까지만 받습니다.
- **3D 형상.** 평평한 층을 쌓은 모양이 아니면 별도의 메시 도구가 필요합니다. Gmsh를 쓰거나, Rust로 직접 빌드하는 자체 도구 [`meshloom`](packages/meshloom/overview.md)을 씁니다. `meshloom`은 아직 합격 판정을 받지 않았습니다.
- **연계.** 정해진 물리의 짝만 함께 풉니다. 열과 응력 모델에서는 열이 응력에 작용하고 그 반대는 없습니다.
- **재료.** 자료집이 작습니다. 물성 대부분은 직접 넣습니다.
- **직접 확인해야 합니다.** 결과를 쓰기 전에 더 촘촘한 메시로 한 번 더 계산하십시오.

## 라이선스

코드와 문서는 [Apache-2.0](../../../../LICENSE)입니다. 일부 자료와 함께 들어 있는 브라우저 라이브러리 three.js는 각자의 조건을 따릅니다. [NOTICE](../../../../NOTICE)와 [제삼자 소프트웨어](third-party.md)를 보십시오.

## 수를 센 방법

저장소 루트에서 실행합니다. 배포할 커밋에서 다시 세십시오.

| 수 | 명령 |
|---|---|
| 125, 102, 83, 42, 49 | `python tools/capability_table.py --check`를 실행한 뒤 [`README.md`](../../../../README.md)의 요약을 읽습니다. 분야별 항목 수는 기능 표의 행 수입니다 |
| 따라 하기 예제 19 | `grep -o "[a-z0-9_]*tutorial[a-z0-9_]*\.md" docs/getting-started/index.md \| sort -u \| wc -l` |
| 공개된 문제 52 | `sed -n '/^## All problems/,/^## NAFEMS/p' docs/packages/galerkin/verification_collection.md \| grep -c '^\| .*\['` |
| 스크립트가 있는 44 | `ls examples/galerkin/verification_*.py \| grep -vc common` |
| 테스트 파일 145 | `ls tests/*/test_crosscheck_*.py \| wc -l` |
| 기록된 항목 693 | `grep -c '^- \*\*Item\*\*' docs/validation/registered-not-met.md` |
