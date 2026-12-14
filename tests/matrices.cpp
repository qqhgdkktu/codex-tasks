// Export the primary matrices for a separate, numerical change-of-basis test.
#define main primary_entry
#include "../audit/cover.cpp"
#undef main
#include <cstdio>

int main() {
    static_assert(sizeof(Matrix)==63*63*16, "native layout required");
    for (int row=0; row<rows; ++row) for (int col=0; col<cols; ++col)
        for (int i=0; i<4; ++i) for (int j=i; j<4; ++j) {
            Matrix m{};
            assemble(m,Node(row,col),start[i],start[j]);
            if (std::fwrite(&m,1,sizeof(m),stdout)!=sizeof(m)) return 1;
        }
    return 0;
}
