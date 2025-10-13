// Unit tests for the utility helper.
package vcf

import (
    "reflect"
    "testing"
)

// Tests for GetDepths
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

// Tests for UpdateGenotypes
func TestUpdateGenotypes(t *testing.T) {
    tests := []struct {
        name string
        genos []string
        altIdx int
        expected []string
    }{
        {
            name: "select first alt allele",
            genos: []string{"0/1:.:10,5,2:.:.:3,2,1:.:."},
            altIdx: 0,
            expected: []string{"0/1:.:10,5:.:.:3:.:."},
        },
        {
            name: "select second alt allele",
            genos: []string{"0/1:.:10,5,2:.:.:3,2,1:.:."},
            altIdx: 1,
            expected: []string{"0/1:.:10,2:.:.:2:.:."},
        },
        {
            name: "missing genotype",
            genos: []string{"."},
            altIdx: 0,
            expected: []string{"."},
        },
    }

    for _, tt := range tests {
        t.Run(tt.name, func(t *testing.T){
            got := UpdateGenotypes(tt.genos, tt.altIdx)
            if len(got) != len(tt.expected) {
                t.Fatalf("UpdateGenotypes length mismatch: got %d, want %d", 
                len(got), len(tt.expected))
            }
            for i := range got {
                if got[i] != tt.expected[i] {
                    t.Errorf("UpdateGenotypes(%q) = %q, want %q", 
                    tt.genos[i], got[i], tt.expected[i])
                }
            }
        })
    }
}

