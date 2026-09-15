#include <stdlib.h>
#include <string.h>
#include <stdio.h>

typedef struct {
    int* coords;
    int coord_count;
    float score;
} Result;

static inline int to_index(const int i, const int j, const int n_col){
    return i * n_col + j;
}

/**
 * Fill the score matrix and the directions matrix with values.
 * The last element in the score matrix will be the total alignment score.
 * In the directions matrix, 1 means that the optimum path came from up, 2 means from left, 3 means from diagonal with mismatch, and 7 means from diagonal with match.
 */
static void build_matrices(
    float* const matrix,
    char* const directions,
    const int n_row,
    const int n_col,
    const char* const a,
    const char* const b
){
    for(int i = 0; i < n_row; i++){
        for(int j = 0; j < n_col; j++){
            const int index = to_index(i, j, n_col);
            if(index == 0){
                matrix[0] = 0;
                directions[0] = 0;
            }else if(i == 0){
                matrix[index] = matrix[to_index(i, j - 1, n_col)] - 1;
                directions[index] = 2;
            }else if(j == 0){
                matrix[index] = matrix[to_index(i - 1, j, n_col)] - 1;
                directions[index] = 1;
            }else{
                const int match = (a[i - 1] == b[j - 1]);
                const int up_score = matrix[to_index(i - 1, j, n_col)] - 1;
                const int left_score = matrix[to_index(i, j - 1, n_col)] - 1;
                const int diagonal_score = matrix[to_index(i - 1, j - 1, n_col)] + (match ? 1 : -1);
                if(diagonal_score >= up_score && diagonal_score >= left_score){
                    matrix[index] = diagonal_score;
                    directions[index] = match ? 7 : 3;
                }else if(up_score > left_score){
                    matrix[index] = up_score;
                    directions[index] = 1;
                }else{
                    matrix[index] = left_score;
                    directions[index] = 2;
                }
            }
        }
    }
}

/**
 * In the returned array, the first n_row * n_col elements are for the row steps
 * and the ret n_row * n_col elements are for the column steps.
 * 1 means that no movement happened in the given direction, 2 means that a step was taken with mismatch,
 * and 6 means that step was taken with match.
 * Unused elements are zeros and there is at least 2 zeros at the end of both of the segments.
 * The steps are in reverse order!
 */
static int* trace_back(char* const directions, const int n_row, const int n_col){
    int i = n_row - 1;
    int j = n_col - 1;
    // this is actually 2 more than what the maximum number of steps can be
    const size_t max_steps = (size_t)(n_row + n_col);
    // the left over elements will be zeros
    int* const row_steps = calloc(2 * max_steps, sizeof(int));
    if(!row_steps) return NULL;
    int* const col_steps = row_steps + max_steps;
    int steps = 0;
    while(i | j){
        const int index = to_index(i, j, n_col);
        const int match = directions[index] & 4;
        const int next_i = i - (directions[index] & 1);
        const int next_j = j - ((directions[index] & 2) >> 1);
        row_steps[steps] = (i - next_i + 1) | match;
        col_steps[steps] = (j - next_j + 1) | match;
        i = next_i;
        j = next_j;
        steps++;
    }
    return row_steps;
}

static int* steps_to_coords(
    const int* const steps,
    const int n_row,
    const int n_col,
    int* const coord_count
){
    const size_t max_steps = (size_t)(n_row + n_col);
    const int* const row_steps = steps;
    const int* const col_steps = steps + max_steps;
    int row_pos = 0;
    int col_pos = 0;
    // the first coordinates are zeros, sot start from index 1
    int coord_index = 1;
    int* const row_coords = calloc(2 * max_steps, sizeof(int));
    if(!row_coords) return NULL;
    int* const col_coords = row_coords + max_steps;
    int i = 0;
    // since the elements are in reverse order, start from the end
    while(row_steps[i]) i++;
    const int last_index = --i;
    for(; i >= 0; i--){
        if(i != last_index && (row_steps[i] != row_steps[i + 1] || col_steps[i] != col_steps[i + 1])){
            row_coords[coord_index] = row_pos;
            col_coords[coord_index] = col_pos;
            coord_index++;
        }
        row_pos += (row_steps[i] & 2) >> 1;
        col_pos += (col_steps[i] & 2) >> 1;
    }
    row_coords[coord_index] = row_pos;
    col_coords[coord_index] = col_pos;
    *coord_count = ++coord_index;
    return row_coords;
}

int needleman_wunsch(const char* const a, const char* const b, Result* const result){
    const int n_row = (int)strlen(a) + 1;
    const int n_col = (int)strlen(b) + 1;
    float* const matrix = malloc((size_t)n_row * (size_t)n_col * sizeof(int));
    if(!matrix) return 1;
    // 1 = from up, 2 = from left, 3 = from diagonal (mismatch), 7 = from diagonal (match)
    char* const directions = malloc((size_t)n_row * (size_t)n_col * sizeof(char));
    if(!directions){
        free(matrix);
        return 1;
    }
    build_matrices(matrix, directions, n_row, n_col, a, b);
    result->score = matrix[to_index(n_row - 1, n_col - 1, n_col)];
    int* const steps = trace_back(directions, n_row, n_col);
    free(matrix);
    free(directions);
    if(!steps) return 1;
    result->coords = steps_to_coords(steps, n_row, n_col, &result->coord_count);
    free(steps);
    if(result->coords) return 0;
    return 1;
}

void free_result(Result* result){
    free(result->coords);
}

int score(const char* const a, const char* const b, float* const score){
    const int n_row = (int)strlen(a) + 1;
    const int n_col = (int)strlen(b) + 1;
    float* const matrix = malloc((size_t)n_row * (size_t)n_col * sizeof(int));
    if(!matrix) return 1;
    for(int i = 0; i < n_row; i++){
        for(int j = 0; j < n_col; j++){
            const int index = to_index(i, j, n_col);
            if(index == 0){
                matrix[0] = 0;
            }else if(i == 0){
                matrix[index] = matrix[to_index(i, j - 1, n_col)] - 1;
            }else if(j == 0){
                matrix[index] = matrix[to_index(i - 1, j, n_col)] - 1;
            }else{
                const int match = (a[i - 1] == b[j - 1]);
                const int up_score = matrix[to_index(i - 1, j, n_col)] - 1;
                const int left_score = matrix[to_index(i, j - 1, n_col)] - 1;
                const int diagonal_score = matrix[to_index(i - 1, j - 1, n_col)] + (match ? 1 : -1);
                if(diagonal_score >= up_score && diagonal_score >= left_score){
                    matrix[index] = diagonal_score;
                }else if(up_score > left_score){
                    matrix[index] = up_score;
                }else{
                    matrix[index] = left_score;
                }
            }
        }
    }
    *score = matrix[n_row * n_col - 1];
    return 0;
}
