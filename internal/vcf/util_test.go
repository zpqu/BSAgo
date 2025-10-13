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
        { name: "invalid DP numeric",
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

// Tests for UpdateInfoField
func TestUpdateInfoField(t *testing.T) {
    tests := []struct {
        name string
        info string
        altIdx int
        expected string
    }{
        {
            name: "single value field unchanged",
            info: "DP=10;AF=0.5",
            altIdx: 1,
            expected: "DP=10;AF=0.5",
        },
        {
            name: "select second alt from AF",
            info: "AF=0.1,0.9;DP=20",
            altIdx: 1,
            expected: "AF=0.9;DP=20",
        },
        {
            name: "select first alt from multiple fields",
            info: "AF=0.2,0.8;AC=1,5;AN=6",
            altIdx: 0,
            expected: "AF=0.2;AC=1;AN=6",
        },
        {
            name: "non key=value field retained",
            info: "AF=0.1,0.9;DB",
            altIdx: 1,
            expected: "AF=0.9;DB",
        },
    }

    for _, tt := range tests {
        t.Run(tt.name, func(t *testing.T) {
            got := UpdateInfoField(tt.info, tt.altIdx)
            if got != tt.expected {
                t.Errorf("UpdateInfoField(%q, %d) = %q, want %q", 
                tt.info, tt.altIdx, got, tt.expected)
            }
        })
    }
}

