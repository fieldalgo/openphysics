# Added

## English

- CAD import: **a solid whose volume cannot be trusted is now warned about.** Every imported solid's kernel volume is compared with the volume of its display mesh, which follows its edges to within 0.01 mm; when they differ by more than the mesh's area times 0.01 mm, which no sound solid can, the reply's `import.volume_check` (`exceeds`) and the file listing, before the import, say so. The part still opens as the file gives it. This finds, for example, a face lifted off its own edges that every kernel test lets through: a 10 mm cube whose top plane sits 0.15 mm above its edges reported 1015 mm³ with no warning. Where the check cannot be made (an open solid, no volume, no display mesh), the reply says it was not checked, and why.

## 한국어

- CAD 가져오기: **부피를 믿기 어려운 솔리드에 이제 경고합니다.** 가져온 솔리드마다 커널 부피를, 모서리를 0.01 mm 안에서 따르는 화면 메시의 부피와 견줍니다. 둘이 메시 넓이 × 0.01 mm보다 더 다르면(바른 솔리드는 그럴 수 없음) 답의 `import.volume_check`(`exceeds`)와, 가져오기 전의 파일 목록이 그렇게 말합니다. 부품은 여전히 파일이 주는 대로 열립니다. 예를 들어 커널의 모든 시험이 통과시키는, 제 모서리에서 들린 면을 찾습니다. 윗면 평면이 모서리보다 0.15 mm 위에 있는 10 mm 정육면체는 경고 없이 1015 mm³를 말했습니다. 검사할 수 없을 때(열린 솔리드, 부피 없음, 화면 메시 없음)는 검사하지 못했다는 것과 그 까닭을 답에 남깁니다.
