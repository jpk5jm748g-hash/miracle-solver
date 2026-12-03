; Public straight-waveguide benchmark, geometry based on Chia et al., Sci Rep 12 12697 (2022).
; Length unit: micrometre. Uniform symmetric SiO2 cladding is an explicit approximation.
; Lossless, nondispersive, no nonlinear material model. Not a calibrated fabrication mask.
(define-param transverse 4)
(define-param pixels 32)
(define-param lambda0 1.55)
(set! geometry-lattice (make lattice (size no-size transverse transverse)))
(set! resolution pixels)
(set! default-material (make dielectric (index 1.444)))
(set! geometry (list (make block (center 0 0 0) (size infinity 0.8 0.31)
                         (material (make dielectric (index 2.46))))))
(set! num-bands 1)
(set! tolerance 1e-9)
(define frequency (/ 1 lambda0))
(define (measure band)
  (print "MODE_VG," (compute-1-group-velocity-component (vector3 1 0 0) band) "\n"))
(print "INPUT," transverse "," pixels "," lambda0 "\n")
(define ks (find-k NO-PARITY frequency 1 1 (vector3 1 0 0) 1e-8
                    (* 1.9 frequency) (* 1.444 frequency) (* 2.46 frequency) measure))
(print "MODE_NEFF," (* lambda0 (car ks)) "\n")
