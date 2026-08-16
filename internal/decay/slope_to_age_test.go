package decay

import (
	"math"
	"testing"
)

// TestAgeIsTheLogarithmOfOnePlusTheSlope covers the step that turns a line into
// a date. Daughter accumulates as exp(lambda*t) - 1, so an isochron slope of m
// means an age of ln(1+m)/lambda. Reading the slope as m/lambda is the first term
// of that logarithm: it is indistinguishable for a young rock, which is why the
// mistake survives, and it is tens to hundreds of millions of years too old
// exactly where this kind of tool is used.
func TestAgeIsTheLogarithmOfOnePlusTheSlope(t *testing.T) {
	// The conversion has to be the exact inverse of the accumulation it undoes.
	for _, s := range All() {
		for _, ageMa := range []float64{0.5, 5, 50, 500, 1500, 2700, 3600, 4560} {
			years := ageMa * 1e6
			slope := s.SlopeFromAge(years)
			back, err := s.AgeFromSlope(slope)
			if err != nil {
				t.Fatalf("%s at %g Ma: %v", s.Code, ageMa, err)
			}
			if math.Abs(back-years) > 1e-9*years {
				t.Fatalf("%s: %g Ma gives a slope of %.12g which comes back as %g Ma",
					s.Code, ageMa, slope, Ma(back))
			}
		}
	}

	rbsr := Of("rb-sr")
	// The Amitsoq slope is 3599 Ma; read linearly it is about 3690 Ma.
	age, err := rbsr.AgeFromSlope(0.05157103)
	if err != nil {
		t.Fatalf("AgeFromSlope: %v", err)
	}
	if got := Ma(age); math.Abs(got-3599.0) > 0.5 {
		t.Fatalf("age=%.6g Ma, want 3599", got)
	}
	if linear := Ma(0.05157103 / rbsr.Lambda); linear-Ma(age) < 80 {
		t.Fatalf("the linear reading is %g Ma and the age is %g Ma; they differ by only %g Ma",
			linear, Ma(age), linear-Ma(age))
	}

	// The wider the ingrowth, the wider the gap. A 235U slope of 1.6776 is 1000 Ma;
	// read linearly it is over 1700 Ma.
	u235 := Of("u-pb-235")
	old, err := u235.AgeFromSlope(1.6775686)
	if err != nil {
		t.Fatalf("AgeFromSlope: %v", err)
	}
	if got := Ma(old); math.Abs(got-1000) > 1 {
		t.Fatalf("age=%.6g Ma, want 1000", got)
	}
	if linear := Ma(1.6775686 / u235.Lambda); linear-Ma(old) < 500 {
		t.Fatalf("the linear reading is %g Ma against an age of %g Ma", linear, Ma(old))
	}

	// ln(1+m) never exceeds m, so the age is never later than the linear reading,
	// with equality only at a slope of zero.
	for _, slope := range []float64{-0.5, -0.01, -1e-9, 0, 1e-9, 0.01, 0.5, 2, 20} {
		got, err := rbsr.AgeFromSlope(slope)
		if err != nil {
			t.Fatalf("a slope of %g: %v", slope, err)
		}
		linear := slope / rbsr.Lambda
		if got > linear+1e-6*math.Abs(linear) {
			t.Fatalf("a slope of %g gives %g yr, which is later than the linear reading %g yr",
				slope, got, linear)
		}
		if slope == 0 && got != 0 {
			t.Fatalf("a slope of zero is an age of zero, got %g", got)
		}
		if slope != 0 && got == linear {
			t.Fatalf("a slope of %g gives exactly the linear reading %g", slope, linear)
		}
	}

	// A young rock is where the two readings agree, to within a few thousand years
	// at ten million.
	young, err := rbsr.AgeFromSlope(rbsr.SlopeFromAge(10e6))
	if err != nil {
		t.Fatalf("AgeFromSlope: %v", err)
	}
	if math.Abs(Ma(young)-10) > 1e-6 {
		t.Fatalf("a ten million year rock came back as %g Ma", Ma(young))
	}

	// The uncertainty follows the same derivative, so it has to agree with a
	// numerical one.
	slope, slopeErr := 0.05157103, 2.959e-5
	step := 1e-9
	up, _ := rbsr.AgeFromSlope(slope + step)
	down, _ := rbsr.AgeFromSlope(slope - step)
	numerical := math.Abs(up-down) / (2 * step) * slopeErr
	if got := rbsr.AgeError(slope, slopeErr); math.Abs(got-numerical) > 1e-4*numerical {
		t.Fatalf("age error %g yr, a numerical derivative gives %g yr", got, numerical)
	}
}
