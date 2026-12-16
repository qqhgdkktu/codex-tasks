// Dense dot products, optional signed-integer replay. Input column and row
// norms are checked in Python. Absolute sums are bounded by 2^53.
#include <cstdint>
#include <algorithm>
#include <thread>
#include <vector>
extern "C" void product(int M, int N, int K, const int32_t *a, const int32_t *b, int64_t *c) {
  auto range = [=](int l, int r) {
    for (int j0=0; j0<N; j0+=96) {
      const int j1=std::min(N,j0+96);
      for (int u=l; u<r; u+=24) {
        const int hi=std::min(u+24,r);
        for (int i=u; i<hi; ++i)
          for (int j=j0; j<j1; ++j) c[i*N+j]=0;
        for (int p=0; p<K; ++p) {
          const int32_t *w=b+p*N;
          for (int i=u; i<hi; ++i) {
            const int64_t v=a[i*K+p];
            if (!v) continue;
            int64_t *dest=c+i*N;
            for (int j=j0; j<j1; ++j) dest[j]+=v*int64_t(w[j]);
          }
        }
      }
    }
  };
  if (int64_t(M)*N*K<3000000) { range(0,M); return; }
  const int count=4;
  std::vector<std::thread> pool;
  for (int i=0; i<count; ++i) pool.emplace_back(range,M*i/count,M*(i+1)/count);
  for(auto &t:pool) t.join();
}
