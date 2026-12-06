#include <SPI.h>

// XIAO nRF52840 Sense, Seeed nRF52 Boards. MCP3208 at 3.3 V.
constexpr uint8_t chipSelect = D3;
constexpr uint32_t periodUs = 10000;
constexpr uint8_t channelCount = 8;
constexpr uint8_t samplesPerChannel = 4;

uint32_t nextFrameUs;
uint32_t frameIndex = 0;
uint32_t lastTick = 0;
uint64_t wrapOffset = 0;

uint16_t readAdc(uint8_t channel) {
  digitalWrite(chipSelect, LOW);
  SPI.transfer(0x06 | (channel >> 2));
  const uint8_t high = SPI.transfer((channel & 0x03) << 6);
  const uint8_t low = SPI.transfer(0);
  digitalWrite(chipSelect, HIGH);
  return ((high & 0x0f) << 8) | low;
}

uint64_t extendMicros(uint32_t tick) {
  if (tick < lastTick) wrapOffset += (UINT64_C(1) << 32);
  lastTick = tick;
  return wrapOffset + tick;
}

void setup() {
  pinMode(chipSelect, OUTPUT);
  digitalWrite(chipSelect, HIGH);
  SPI.begin();
  Serial.begin(115200);
  nextFrameUs = micros();
  lastTick = nextFrameUs;
}

void loop() {
  const uint32_t start = micros();
  if (static_cast<int32_t>(start - nextFrameUs) < 0) return;
  const uint32_t lateFrames = (start - nextFrameUs) / periodUs;
  frameIndex += lateFrames;
  nextFrameUs += (lateFrames + 1) * periodUs;
  const uint32_t sequence = frameIndex++;
  const uint64_t timestamp = extendMicros(start);

  // Avoid waiting on USB when no terminal is attached.
  if (!Serial) return;
  uint16_t totals[channelCount] = {};
  SPI.beginTransaction(SPISettings(500000, MSBFIRST, SPI_MODE0));
  for (uint8_t sample = 0; sample < samplesPerChannel; ++sample) {
    for (uint8_t channel = 0; channel < channelCount; ++channel) {
      totals[channel] += readAdc(channel);
    }
  }
  SPI.endTransaction();
  const uint32_t scanUs = micros() - start;
  char frame[120];
  const int length = snprintf(
      frame, sizeof(frame), "F1,%lu,%llu,%lu,%u,%u,%u,%u,%u,%u,%u,%u\n",
      static_cast<unsigned long>(sequence),
      static_cast<unsigned long long>(timestamp),
      static_cast<unsigned long>(scanUs),
      totals[0] / samplesPerChannel, totals[1] / samplesPerChannel,
      totals[2] / samplesPerChannel, totals[3] / samplesPerChannel,
      totals[4] / samplesPerChannel, totals[5] / samplesPerChannel,
      totals[6] / samplesPerChannel, totals[7] / samplesPerChannel);
  if (length > 0 && static_cast<size_t>(length) < sizeof(frame)) {
    Serial.write(reinterpret_cast<const uint8_t *>(frame), length);
  }
}
