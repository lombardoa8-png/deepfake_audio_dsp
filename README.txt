Deepfake Audio DSP Block - Ready to Push

1) Unzip this folder.
2) Open terminal inside the folder:
       edge-impulse-blocks push
3) Choose your Edge Impulse project.

Thingy:53 Deployment:
- After training, go to Deployment -> Firmware -> Nordic nRF Connect SDK.
- Download the firmware, build with west/cmake and flash:
       west build -b thingy53_nrf5340_cpuapp
       west flash
