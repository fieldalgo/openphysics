# Changed

## English

- CAD worker: **the samplings of one meshing size reuse what the first found.** The kernel's closest points,
  normals and chart parameters on the cut bodies, and each triangle's measure on a plane or an analytic surface,
  are now kept from one sampling to the next of the same size instead of being asked again. The third sampling,
  made beside the second, starts with a copy. Each is a pure function of what it is keyed by, so every answer is
  the same to the byte. Measured on public NIST parts: FTC-07 `rd` at h 20.32 has its second and third samplings at
  about 5 s instead of 12.5 s each; CTC-02 AP203 at h 58.35 has its second at 13.8 s instead of about 21 s. Each map
  holds at most 262,144 entries; past that a question is asked of the kernel again, and the answer is the same,
  only slower.

## 한국어

- CAD 작업기: **한 메시 크기의 표본들이 첫 표본이 찾은 것을 다시 씁니다.** 자른 몸체에서 커널이 찾은 최근접점, 법선,
  차트 매개변수와, 평면이나 해석 곡면 위 삼각형의 측정값을 같은 크기의 다음 표본에서 다시 묻지 않고 그대로 씁니다.
  둘째 표본 옆에서 만드는 셋째 표본은 그 복사본으로 시작합니다. 모두 키로 삼은 값만의 함수라서 답은 바이트까지
  같습니다. 공개 NIST 부품에서 잰 값: FTC-07 `rd`(h 20.32)의 둘째와 셋째 표본이 각각 약 12.5 s에서 약 5 s로,
  CTC-02 AP203(h 58.35)의 둘째가 약 21 s에서 13.8 s로 줄었습니다. 표마다 항목은 262,144개까지 두고, 넘으면 커널에
  다시 묻습니다. 답은 같고 느려질 뿐입니다.
