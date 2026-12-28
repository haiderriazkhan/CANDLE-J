(ns candle-j.going-native
  "Zero-copy interface to the C++ ONLM filter."
  (:require [tech.v3.datatype.ffi :as ffi]
            [tech.v3.tensor :as dtt]
            [tech.v3.datatype :as dtype]
            [clojure.java.io :as io]))

(ffi/set-ffi-impl! :jdk)

(ffi/define-library! onlm-lib
  '{:onlm_f32
    {:rettype :int32
     :argtypes [[image :pointer]
                [reference :pointer]
                [sigma :pointer]
                [output :pointer]
                [z :int32]
                [y :int32]
                [x :int32]
                [search-radius :int32]
                [patch-radius :int32]
                [beta :float32]]}}
  nil nil)

;; (ffi/library-singleton-set!
;;  onlm-lib
;;  (.getAbsolutePath (io/file "target/native/libonlm.dylib")))

(defn denoise [image medianImage noiseEstimate search-radius patch-radius beta]
  (let [[z y x :as dims]
        (dtype/shape image)
        output (dtt/native-tensor dims :float32 {:uninitialized? true})
        status (onlm_f32 image
                         medianImage
                         noiseEstimate
                         output
                         z y x
                         search-radius
                         patch-radius
                         beta)]
    (when-not (zero? status)
      (throw (ex-info "ONLM failed" {:status status})))
    output))
