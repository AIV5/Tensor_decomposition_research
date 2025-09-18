#include <bitset>
#include <array>
#include <bit>

template<size_t M>
class SolutionsIterator {
    std::bitset<M> current_solution;
    uint64_t k;
    const std::array<std::bitset<M>, M>& kernel_basis;
public:
    SolutionsIterator(
        std::bitset<M> specific_solution,
        uint64_t index, 
        const std::array<std::bitset<M>, M>& basis)
    : current_solution(specific_solution)
    , k(index)
    , kernel_basis(basis)
    {}

    SolutionsIterator& operator++() {
        ++k;
        current_solution ^= kernel_basis[std::countr_zero(k)];
        return *this;
    }

    bool operator==(const SolutionsIterator& oth) const {
        return k == oth.k;
    }

    std::bitset<M>& operator*() {
        return current_solution;
    }

    std::bitset<M> operator*() const {
        return current_solution;
    }
};

template<int N, int M>
class GenSolutions {
    std::bitset<M> specific_solution{0};
    int kernel_dimension{0};
    std::array<std::bitset<M>, M> kernel_basis{0};
public:
    GenSolutions(std::array<std::bitset<M+1>, N>& augmented_matrix) {
        std::array<int, M> column_order;
        int leading_columns = 0;
        for (int k = 0; k < M; ++k) {
            if (!augmented_matrix[leading_columns][k]) {
                for (int i = leading_columns + 1; i < N; ++i) {
                    if (augmented_matrix[i][k]) {
                        augmented_matrix[leading_columns] ^= augmented_matrix[i];
                        break;
                    }
                }
            }
            if (!augmented_matrix[leading_columns][k]) {
                column_order[M-1-k + leading_columns] = k;
                continue;
            }
            column_order[leading_columns] = k;
            for (int i = leading_columns + 1; i < N; ++i) {
                if (augmented_matrix[i][k]) {
                    augmented_matrix[i] ^= augmented_matrix[leading_columns];
                }
            }
            ++leading_columns;
        }
        for (int i = leading_columns; i < N; ++i) {
            if (augmented_matrix[i][M]) {
                kernel_dimension = -1;
                return;
            }
        }
        kernel_dimension = M - leading_columns;
        for (int i = leading_columns - 1; i > 0; --i) {
            int k = column_order[i];
            for (int j = 0; j < i; ++j) {
                if (augmented_matrix[j][k]) {
                    augmented_matrix[j] ^= augmented_matrix[i];
                }
            }
        }
        for (int i = 0; i < leading_columns; ++i) {
            int k = column_order[i];
            specific_solution[k] = augmented_matrix[i][M];
        }
        for (int i = 0; i < kernel_dimension; ++i) {
            int k = column_order[leading_columns + i];
            kernel_basis[i][k] = 1;
            for (int j = 0; j < leading_columns; ++j) {
                kernel_basis[i][column_order[j]] = augmented_matrix[j][k];
            }
        }
    }

    SolutionsIterator<M> begin() const {
        return SolutionsIterator(specific_solution, 0, kernel_basis);
    }

    SolutionsIterator<M> end() const {
        uint64_t n = 0;
        if (kernel_dimension >= 0) {
            n = 1ull << kernel_dimension;
        }
        return SolutionsIterator(specific_solution, n, kernel_basis);
    }
};

