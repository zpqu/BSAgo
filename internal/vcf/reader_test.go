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

// setupTestFile creates a temporary VCF file and returns its path.
func setupTestFile(content string, compressed bool) (string, error) {
	f, err := os.CreateTemp("", "test-*.vcf")
	if err != nil {
		return "", err
	}
	defer f.Close()

	var writer io.WriteCloser = f
	if compressed {
		gzw := gzip.NewWriter(f)
		writer = gzw
		defer gzw.Close()
	}

	_, err = writer.Write([]byte(content))
	if err != nil {
		os.Remove(f.Name())
		return "", err
	}

	return f.Name(), nil
}

// TestOpen_ReadHeader tests reading header and title line.
func TestOpen_ReadHeader(t *testing.T) {
	path, err := setupTestFile(testVCF, false)
	if err != nil {
		t.Fatalf("setup test file: %v", err)
	}
	defer os.Remove(path)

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
