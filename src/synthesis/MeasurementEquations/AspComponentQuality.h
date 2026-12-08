#ifndef SYNTHESIS_ASPCOMPONENTQUALITY_H
#define SYNTHESIS_ASPCOMPONENTQUALITY_H

#include <cmath>

namespace casa {
// Per-minor-cycle state. Zero improvement is rejected, but only strictly
// positive objective changes count toward early minor-cycle termination.
class AspComponentQuality {
public:
  void reset() { positiveCount_ = 0; }
  bool evaluate(double dotRC, double normC2, double normR2, double gain) {
    delta_ = -2.0 * gain * dotRC + gain * gain * normC2;
    finite_ = std::isfinite(delta_) && std::isfinite(dotRC)
           && std::isfinite(normC2) && std::isfinite(normR2);
    positiveCount_ = finite_ && delta_ > 0.0 ? positiveCount_ + 1 : 0;
    return finite_ && delta_ < 0.0;
  }
  double delta() const { return delta_; }
  bool finite() const { return finite_; }
  bool switchRequested() const { return positiveCount_ >= 3; }
  unsigned positiveCount() const { return positiveCount_; }
private:
  unsigned positiveCount_ = 0;
  double delta_ = 0.0;
  bool finite_ = true;
};
}
#endif
