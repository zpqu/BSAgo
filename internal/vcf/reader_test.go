// Unit tests for the VCF reader.
package vcf

import (
	"compress/gzip"
	//"fmt"
	"io"
	"os"
	//"strings"
	"testing"
)

const testVCF = `##fileformat=VCFv4.2
##source=FreeBayes
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	parent_a	parent_b	bulk_wt	bulk_mt
chr1	100	.	A	T	30	PASS	AF=0.5	GT:DP	0/1:30,20	1/1:0,15	0/0:25,0	0/1:20,18
chr1	200	.	C	T,G	40	PASS	AF=0.2,0.8	GT:DP:AO	0/1:40,30,10:30,10	1/2:0,5,35:5,35	0/0:50,0,0:0,0	1/1:10,0,40:0,40
chr2	300	.	G	A	50	LOW_COV	AF=0.1	GT:DP	0/0:100	./.:.,.	0/1:40,30	1/1:0,50
`

// setupTestFile creates a temporary VCF file and returns its path 
// and a cleanup function. If 'compressed' is true, saves as .vcf.gz.
//
// Usage in tests:
//  path, cleanup, err := setupTestFile(content, true)
//  if err != nil { t.Fatal(err) }
//  defer cleanup()
func setupTestFile(content string, compressed bool) (string, func(), error) {
    // Pick suffix based on compression
    pattern := "test-*.vcf"
    if compressed {
        pattern = "test-*.vcf.gz"
    }

	f, err := os.CreateTemp("", pattern)
	if err != nil {
		return "", func() {}, err
	}

	var writer io.WriteCloser = f
	if compressed {
		writer = gzip.NewWriter(f)
	}

    // Write content
	_, err = writer.Write([]byte(content))
	if err != nil {
        writer.Close()
		os.Remove(f.Name())
		return "", func() {}, err
	}

    // Close writer (also closes f if compressed)
    if err := writer.Close(); err != nil {
        os.Remove(f.Name())
        return "", func() {}, err
    }

    // Cleanup function: remove file when test is done
    cleanup := func() {
        os.Remove(f.Name())
    }

	return f.Name(), cleanup, nil
}

// TestOpen_ReadHeader tests reading header and title line.
func TestOpen_ReadHeader(t *testing.T) {
	path, cleanup, err := setupTestFile(testVCF, false)
	if err != nil {
		t.Fatalf("setup test file: %v", err)
	}
	defer cleanup()

	reader, err := Open(path)
	if err != nil {
		t.Fatalf("Open: %v", err)
	}
	defer reader.Close()

	headers, title, err := reader.ReadHeader()
	if err != nil {
		t.Fatalf("ReadHeader: %v", err)
	}

	if len(headers) != 3 {
		t.Errorf("expected 3 header lines, got %d", len(headers))
	}
	if headers[0] != "##fileformat=VCFv4.2" {
		t.Errorf("missing fileformat header")
	}
	if headers[1] != "##source=FreeBayes" {
		t.Error("missing source header")
	}

	if len(title) < 9 {
		t.Error("missing fields in title line")
	}
	if title[0] != "#CHROM" {
		t.Error("title[0] should be #CHROM")
	}
	if title[9] != "parent_a" {
		t.Error("sample name not parsed correctly")
	}
}

