// Unit tests for the utility helper.
package vcf

import (
    "reflect"
    "testing"
)

func TestGetDepths(t *testing.T) {
    tests := []struct {
        name string
        genos []string
        expected []int
    }{
        {
            name: "standard genotypes",
            genos: []string{"0/1:.:10,5", "1/1:.:3,7"},
            expected: []int{15, 10},
        }, 
        {
            name: "missing DP field",
            genos: []string{"0/0:.:.", "."},
            expected: []int{0, 0},
        },
        {
            name: "invalid DP numeric",
            genos: []string{"0/1:.:a,b"},
            expected: []int{0},
        },
        {
            name: "incomplete DP parts",
            genos: []string{"0/1:.:5"},
            expected: []int{0},
        },
    }

    for _, tt := range tests {
        t.Run(tt.name, func(t *testing.T) {
            got := GetDepths(tt.genos)
            if !reflect.DeepEqual(got, tt.expected) {
                t.Errorf("GetDepths(%v) = %v; want %v", tt.genos, got, tt.expected)
            }
        })
    }
}

