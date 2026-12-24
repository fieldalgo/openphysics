# Changed

## English

- Studio CAD: **the count before meshing measures wall thickness in a fraction of the time.** It measured every pair of surface samples within reach of each other, 34 million on NIST CTC-02 in 17 s. Groups of samples that cannot face each other, or not nearer than a sample already found, are now left out by their boxes, and the thickness is the same to the last bit in 2 s. With the inner sides found at once, that part's count takes 3.9 s instead of 33 s, and NIST STC-07's 2.2 s instead of 8.2 s. The order in which the thickness is summed is now written out, so a count no longer depends on the processor; on some processors its last digit can differ from before.

## 한국어

- Studio CAD: **메시 전의 셈이 벽 두께를 훨씬 짧은 시간에 잽니다.** 지금까지는 서로 닿을 수 있는 거리의 표면 표본 쌍을 모두 쟀고, NIST CTC-02에서는 3,400만 쌍에 17초가 들었습니다. 이제 서로 마주 볼 수 없거나 이미 찾은 표본보다 가까울 수 없는 표본 묶음을 그 상자로 걸러 내며, 두께는 마지막 비트까지 같고 2초가 걸립니다. 안쪽을 한 번에 찾는 것과 함께, 이 부품의 셈은 33초 대신 3.9초, NIST STC-07의 셈은 8.2초 대신 2.2초 걸립니다. 두께를 더하는 순서를 이제 정해 두어 센 수가 더는 프로세서에 따라 달라지지 않으며, 일부 프로세서에서는 마지막 자리가 전과 다를 수 있습니다.
