# Added

## English

- Studio: **CAD mesh and heat refusals worded from their code**. A mesher failure on a valid model names the body and the step (boundary recovery, point insertion or rounding) and suggests another mesh size or curve tolerance; a failure in Studio's own steps (`plc`, `regions`, `internal`) asks for a report instead. A mesh with nearly flat tetrahedra gives its smallest relative volume (*about 0* when rounding makes it zero or negative), and a failed heat balance check gives its error in percent. Both suggest another curve tolerance or mesh size. All are in English and Korean, and the mesher's own text is no longer shown. [Workspace](docs/packages/simcase/workspace.md#materials-interfaces-and-conditions-version-6).

## 한국어

- Studio: **CAD 메시·열해석 거부를 코드로 설명**. 유효한 모델에서 메시 생성기가 실패하면 바디와 단계(경계 복원, 점 삽입, 반올림)를 알리고 다른 메시 크기나 곡선 허용오차를 권합니다. Studio 자체 단계(`plc`, `regions`, `internal`)의 실패는 대신 문제를 알려 달라고 합니다. 거의 납작한 사면체가 있는 메시는 가장 작은 상대 부피(반올림으로 0이나 음수가 되면 *약 0*)를, 열수지 검사 실패는 오차를 백분율로 보여 주고, 둘 다 다른 곡선 허용오차나 메시 크기를 권합니다. 모두 영어와 한국어로 나오며, 메시 생성기 자체의 문장은 더 이상 보이지 않습니다. [작업 공간](packages/simcase/workspace.md#재료-경계면-조건버전-6).
