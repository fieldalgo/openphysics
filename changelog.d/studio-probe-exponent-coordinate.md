# Fixed

## English

- Studio: a probe or profile coordinate typed with its own exponent, such as `1.5e2` nm, is read as 150 nm. It was read as not-a-number and stored, after which every render, Save, Export and browser recovery of the session failed with "Invalid saved probe position." and Clear point did not recover it. A coordinate that is not a finite number is now refused before it is stored. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- Studio: `1.5e2` nm처럼 지수를 붙여 입력한 탐침·프로파일 좌표를 150 nm로 읽습니다. 이전에는 숫자가 아닌 값으로 읽어 저장했고, 그 뒤 세션의 모든 그리기, Save, Export, 브라우저 복구가 "Invalid saved probe position."으로 실패했으며 Clear point로도 되돌릴 수 없었습니다. 유한한 수가 아닌 좌표는 이제 저장하기 전에 거부합니다. [작업 공간](packages/simcase/workspace.md).
