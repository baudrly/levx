// three.js views: the matrix as a relief, and the genome folded so that
// repeated loci touch.

import * as THREE from '../vendor/three.min.js';

const RELIEF_HEIGHT = 0.3;
const TUBE_SIDES = 8;

export class Scene3D {
    #renderer;
    #scene = new THREE.Scene();
    #camera = new THREE.PerspectiveCamera(38, 1, 0.01, 100);
    #controls;
    #content = new THREE.Group();
    #markers = [];
    #tubes = [];
    #raycaster = new THREE.Raycaster();
    #kind = null;
    #radius = 1;
    /** Called with the grid point under the pointer in the fold view, or `null`. */
    onHover = () => {};

    constructor(container) {
        this.container = container;
        const style = getComputedStyle(container);
        const color = (name) => new THREE.Color(style.getPropertyValue(name).trim());
        this.#renderer = new THREE.WebGLRenderer({ antialias: true, preserveDrawingBuffer: true });
        this.#renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
        this.#renderer.setClearColor(color('--print'));
        container.appendChild(this.#renderer.domElement);
        this.#scene.fog = new THREE.Fog(color('--print'), 6, 14);
        this.#camera.far = 200;
        const sun = new THREE.DirectionalLight(0xffffff, 2.4);
        sun.position.set(-3, 5, 2);
        this.#scene.add(new THREE.HemisphereLight(0xdcebff, 0x0a1830, 1.5), sun, this.#content);

        this.#controls = new THREE.OrbitControls(this.#camera, this.#renderer.domElement);
        this.#controls.enableDamping = true;
        this.#controls.autoRotateSpeed = 0.6;
        this.#controls.addEventListener('start', () => (this.#controls.autoRotate = false));

        this.#markers = ['--sun', '--rose'].map((name) => {
            const marker = new THREE.Mesh(new THREE.SphereGeometry(1, 20, 14), new THREE.MeshBasicMaterial({ color: color(name) }));
            marker.visible = false;
            this.#scene.add(marker);
            return marker;
        });
        this.linkColor = color('--sun');

        new ResizeObserver(() => this.#resize()).observe(container);
        this.#renderer.domElement.addEventListener('pointermove', (event) => this.#pick(event));
        this.#renderer.domElement.addEventListener('pointerleave', () => this.onHover(null));
    }

    #resize() {
        const { clientWidth: width, clientHeight: height } = this.container;
        if (!width || !height) return;
        this.#renderer.setSize(width, height);
        this.#camera.aspect = width / height;
        this.#camera.updateProjectionMatrix();
    }

    /** Starts or stops rendering; hidden scenes cost nothing. */
    setActive(active) {
        if (active) this.#resize();
        this.#renderer.setAnimationLoop(
            active
                ? () => {
                      this.#controls.update();
                      this.#renderer.render(this.#scene, this.#camera);
                  }
                : null,
        );
    }

    /** Swaps the scene content; a new kind or size of content also resets the camera
     *  to look along `direction` from far enough to fit a sphere of `radius`. */
    #replace(kind, objects, direction, radius) {
        this.#content.traverse((object) => {
            object.geometry?.dispose();
            object.material?.dispose();
        });
        this.#content.clear();
        this.#content.add(...objects);
        this.#markers.forEach((marker) => (marker.visible = false));
        if (this.#kind !== kind || Math.abs(radius / this.#radius - 1) > 0.2) {
            const distance = (1.15 * radius) / Math.sin((this.#camera.fov * Math.PI) / 360);
            this.#camera.position.set(...direction).setLength(distance);
            this.#scene.fog.near = distance;
            this.#scene.fog.far = distance + 6 * radius;
            this.#controls.target.set(0, 0, 0);
            this.#controls.autoRotate = !window.matchMedia('(prefers-reduced-motion: reduce)').matches;
            this.#kind = kind;
            this.#radius = radius;
        }
    }

    /**
     * Relief of a `side × side` grid: `levels` in [0, 1] set the height and
     * `colors` (RGB bytes) the surface colour. Row 0 is at the back.
     */
    showRelief(side, levels, colors) {
        const geometry = new THREE.PlaneGeometry(2, 2, side - 1, side - 1);
        geometry.rotateX(-Math.PI / 2);
        const position = geometry.attributes.position;
        const tint = new THREE.Color();
        const rgb = new Float32Array(3 * side * side);
        for (let k = 0; k < side * side; k++) {
            position.setY(k, levels[k] * RELIEF_HEIGHT);
            tint.setRGB(colors[3 * k] / 255, colors[3 * k + 1] / 255, colors[3 * k + 2] / 255, THREE.SRGBColorSpace);
            tint.toArray(rgb, 3 * k);
        }
        geometry.setAttribute('color', new THREE.BufferAttribute(rgb, 3));
        geometry.computeVertexNormals();
        const material = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.8, metalness: 0.05, side: THREE.DoubleSide });
        this.#tubes = [];
        this.#replace('relief', [new THREE.Mesh(geometry, material)], [1.9, 1.7, 2.3], Math.SQRT2);
    }

    /**
     * Fold: `coords` are xyz triples per grid point, `offsets` the first point of
     * every sequence (then the total), `colors` RGB bytes per point and `links`
     * pairs of points to join with a thin line.
     */
    showFold(coords, offsets, colors, links) {
        const point = (i) => new THREE.Vector3(coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]);
        let reach = 0;
        for (let k = 0; k < coords.length; k += 3) reach = Math.max(reach, Math.hypot(coords[k], coords[k + 1], coords[k + 2]));
        const radius = 0.011 * reach;
        const tint = new THREE.Color();
        const objects = [];
        this.#tubes = [];
        for (let chrom = 0; chrom + 1 < offsets.length; chrom++) {
            const [first, last] = [offsets[chrom], offsets[chrom + 1]];
            if (last - first < 2) continue;
            const curve = new THREE.CatmullRomCurve3(Array.from({ length: last - first }, (_, k) => point(first + k)));
            const segments = Math.min(3 * (last - first), 9000);
            const geometry = new THREE.TubeGeometry(curve, segments, radius, TUBE_SIDES);
            const rgb = new Float32Array(3 * (segments + 1) * (TUBE_SIDES + 1));
            for (let ring = 0; ring <= segments; ring++) {
                const i = first + Math.round((ring / segments) * (last - first - 1));
                tint.setRGB(colors[3 * i] / 255, colors[3 * i + 1] / 255, colors[3 * i + 2] / 255, THREE.SRGBColorSpace);
                for (let side = 0; side <= TUBE_SIDES; side++) tint.toArray(rgb, 3 * (ring * (TUBE_SIDES + 1) + side));
            }
            geometry.setAttribute('color', new THREE.BufferAttribute(rgb, 3));
            const tube = new THREE.Mesh(geometry, new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.45, metalness: 0.1 }));
            tube.userData = { first, count: last - first, segments };
            this.#tubes.push(tube);
            objects.push(tube);
        }
        if (links.length) {
            const ends = new Float32Array(links.flatMap(([a, b]) => [...point(a).toArray(), ...point(b).toArray()]));
            const geometry = new THREE.BufferGeometry();
            geometry.setAttribute('position', new THREE.BufferAttribute(ends, 3));
            objects.push(new THREE.LineSegments(geometry, new THREE.LineBasicMaterial({ color: this.linkColor, transparent: true, opacity: 0.55 })));
        }
        this.#replace('fold', objects, [2.6, 1.8, 3.4], reach);
        this.fold = { point, radius };
    }

    /** Marks up to two grid points on the fold. */
    setMarkers(points) {
        this.#markers.forEach((marker, k) => {
            marker.visible = this.#kind === 'fold' && points[k] !== undefined;
            if (marker.visible) {
                marker.position.copy(this.fold.point(points[k]));
                marker.scale.setScalar(this.fold.radius * 2.6);
            }
        });
    }

    #pick(event) {
        if (!this.#tubes.length) return;
        const bounds = this.#renderer.domElement.getBoundingClientRect();
        const pointer = new THREE.Vector2(
            ((event.clientX - bounds.left) / bounds.width) * 2 - 1,
            1 - ((event.clientY - bounds.top) / bounds.height) * 2,
        );
        this.#raycaster.setFromCamera(pointer, this.#camera);
        const [hit] = this.#raycaster.intersectObjects(this.#tubes);
        if (!hit) return this.onHover(null);
        const { first, count, segments } = hit.object.userData;
        const ring = Math.floor(hit.faceIndex / (2 * TUBE_SIDES));
        this.onHover(first + Math.round((ring / segments) * (count - 1)));
    }

    /** PNG of the current frame. */
    toBlob() {
        this.#renderer.render(this.#scene, this.#camera);
        return new Promise((resolve) => this.#renderer.domElement.toBlob(resolve, 'image/png'));
    }
}
